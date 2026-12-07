from __future__ import annotations

import argparse
import csv
import os
import re
import tempfile
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "matplotlib-cache"))

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
except ModuleNotFoundError as exc:
    raise SystemExit(
        "matplotlib is required. Install it with: python3 -m pip install matplotlib"
    ) from exc


NON_METAL_TIMEPOINT = 10.0
LABELING_TIME_SECONDS = 180

METAL_TIMEPOINTS = {
    "MgCl2": {
        100.0: 1.0,
        200.0: 2.0,
        500.0: 5.0,
        1000.0: 10.0,
        1200.0: 20.0,
    },
    "CaCl2": {
        1800.0: 0.01,
        2001.0: 0.1,
        2500.0: 0.5,
        3100.0: 1.0,
        4200.0: 2.0,
    },
}

METAL_STYLE = {
    "CaCl2": {"color": "#cf4b3e", "marker": "o"},
    "MgCl2": {"color": "#3478b8", "marker": "s"},
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Create CaCl2/MgCl2 concentration-response plots for every peptide "
            "in an HDExaminer SummaryTable CSV."
        )
    )
    parser.add_argument("csv_path", type=Path, help="HDExaminer SummaryTable CSV.")
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help=(
            "Output directory. Default: '<CSV directory>/metal_concentration_plots'."
        ),
    )
    parser.add_argument(
        "--state",
        action="append",
        dest="states",
        help=(
            "Protein State to process. May be specified more than once. "
            "Default: process every State."
        ),
    )
    parser.add_argument(
        "--format",
        choices=("png", "pdf", "both"),
        default="both",
        help=(
            "Output format. 'png' creates individual PNG files, 'pdf' creates one "
            "multipage PDF, and 'both' creates both. Default: both."
        ),
    )
    parser.add_argument(
        "--log-x",
        action="store_true",
        help="Use a logarithmic x-axis. The default is a linear x-axis.",
    )
    return parser.parse_args()


def to_float(value: str | None, default: float = 0.0) -> float:
    if value in (None, "", "n/a", "N/A"):
        return default
    return float(value)


def safe_filename(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", value).strip("_")


def load_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def group_rows(
    rows: list[dict[str, str]], selected_states: list[str]
) -> dict[tuple[str, str, int, int, str], list[dict[str, str]]]:
    groups: dict[
        tuple[str, str, int, int, str], list[dict[str, str]]
    ] = {}
    for row in rows:
        state = row["Protein State"]
        if state not in selected_states:
            continue
        key = (
            state,
            row["Protein"],
            int(row["Start"]),
            int(row["End"]),
            row["Sequence"],
        )
        groups.setdefault(key, []).append(row)
    return groups


def build_series(
    peptide_rows: list[dict[str, str]],
) -> tuple[dict[str, list[dict[str, float]]], list[str]]:
    rows_by_timepoint = {
        to_float(row["Deut Time (sec)"]): row for row in peptide_rows
    }
    warnings: list[str] = []
    baseline = rows_by_timepoint.get(NON_METAL_TIMEPOINT)
    if baseline is None:
        return {}, ["missing non-metal timepoint 10 sec"]

    baseline_point = {
        "timepoint": NON_METAL_TIMEPOINT,
        "concentration": 0.0,
        "uptake": to_float(baseline["#D"]),
        "stddev": to_float(baseline.get("Stddev")),
        "replicates": to_float(baseline.get("#Rep")),
    }

    series: dict[str, list[dict[str, float]]] = {}
    for metal, mapping in METAL_TIMEPOINTS.items():
        points = [baseline_point.copy()]
        for timepoint, concentration in mapping.items():
            row = rows_by_timepoint.get(timepoint)
            if row is None:
                warnings.append(f"missing {metal} timepoint {timepoint:g} sec")
                continue
            points.append(
                {
                    "timepoint": timepoint,
                    "concentration": concentration,
                    "uptake": to_float(row["#D"]),
                    "stddev": to_float(row.get("Stddev")),
                    "replicates": to_float(row.get("#Rep")),
                }
            )
        series[metal] = sorted(points, key=lambda point: point["concentration"])
    return series, warnings


def create_peptide_figure(
    identity: tuple[str, str, int, int, str],
    series: dict[str, list[dict[str, float]]],
    log_x: bool,
) -> plt.Figure:
    state, protein, start, end, sequence = identity
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 9,
            "axes.labelsize": 10,
            "axes.titlesize": 11,
            "axes.linewidth": 0.9,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "legend.fontsize": 9,
            "savefig.dpi": 300,
        }
    )

    fig, axes = plt.subplots(
        1,
        2,
        figsize=(11.5, 4.8),
        sharey=True,
        constrained_layout=True,
    )
    fig.suptitle(
        f"{sequence} ({start}-{end}) | {LABELING_TIME_SECONDS} s labeling | {state}",
        fontsize=12,
    )

    all_uptake = []
    all_errors = []
    for points in series.values():
        all_uptake.extend(point["uptake"] for point in points)
        all_errors.extend(point["stddev"] for point in points)
    y_min = min(value - error for value, error in zip(all_uptake, all_errors))
    y_max = max(value + error for value, error in zip(all_uptake, all_errors))
    y_range = y_max - y_min
    y_padding = max(0.15, y_range * 0.25)

    for ax, metal in zip(axes, ("CaCl2", "MgCl2")):
        points = series[metal]
        baseline = next(point for point in points if point["concentration"] == 0)
        metal_points = [
            point for point in points if point["concentration"] != 0
        ]
        style = METAL_STYLE[metal]

        ax.errorbar(
            [point["concentration"] for point in metal_points],
            [point["uptake"] for point in metal_points],
            yerr=[point["stddev"] for point in metal_points],
            color=style["color"],
            marker=style["marker"],
            markersize=5,
            linewidth=1.5,
            elinewidth=1,
            capsize=3,
        )
        ax.axhline(
            baseline["uptake"],
            color="#555555",
            linestyle="--",
            linewidth=1.2,
            label=f"Non-metal: {baseline['uptake']:.3f} #D",
        )
        ax.axhspan(
            baseline["uptake"] - baseline["stddev"],
            baseline["uptake"] + baseline["stddev"],
            color="#bdbdbd",
            alpha=0.3,
            linewidth=0,
            label=f"Non-metal SD: +/-{baseline['stddev']:.3f}",
        )

        if log_x:
            ax.set_xscale("log", base=10)

        concentrations = [
            point["concentration"] for point in metal_points
        ]
        ax.set_xticks(concentrations)
        ax.set_xticklabels(
            [f"{value:g}" for value in concentrations],
            rotation=35,
            ha="right",
        )
        ax.set_xlabel(f"{metal} concentration (mM)")
        ax.set_title(metal)
        ax.set_ylim(max(0, y_min - y_padding), y_max + y_padding)
        ax.grid(True, color="#dddddd", linewidth=0.7, alpha=0.85)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.legend(frameon=False, loc="best")

    axes[0].set_ylabel("Deuterium uptake (#D)")
    return fig


def write_combined_data(
    path: Path,
    all_data: list[
        tuple[
            tuple[str, str, int, int, str],
            str,
            dict[str, float],
        ]
    ],
) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "Protein State",
                "Protein",
                "Start",
                "End",
                "Sequence",
                "Metal",
                "Concentration (mM)",
                "D uptake (#D)",
                "Stddev",
                "#Rep",
                "HDExaminer timepoint (sec)",
                "Actual labeling time (sec)",
            ]
        )
        for identity, metal, point in all_data:
            state, protein, start, end, sequence = identity
            writer.writerow(
                [
                    state,
                    protein,
                    start,
                    end,
                    sequence,
                    metal,
                    point["concentration"],
                    point["uptake"],
                    point["stddev"],
                    int(point["replicates"]),
                    point["timepoint"],
                    LABELING_TIME_SECONDS,
                ]
            )


def main() -> None:
    args = parse_args()
    csv_path = args.csv_path.expanduser()
    if not csv_path.exists():
        raise SystemExit(f"Input CSV does not exist: {csv_path}")

    rows = load_rows(csv_path)
    available_states = sorted({row["Protein State"] for row in rows})
    selected_states = args.states or available_states
    unknown_states = sorted(set(selected_states) - set(available_states))
    if unknown_states:
        raise SystemExit(
            f"Unknown State(s): {', '.join(unknown_states)}. "
            f"Available: {', '.join(available_states)}"
        )

    groups = group_rows(rows, selected_states)
    output_dir = args.output_dir or csv_path.parent / "metal_concentration_plots"
    output_dir.mkdir(parents=True, exist_ok=True)

    generated = 0
    figures_generated = 0
    skipped = 0
    all_data = []
    warning_rows = []
    combined_pdf_path = output_dir / "all_peptides_metal_concentration_plots.pdf"
    pdf_pages = PdfPages(combined_pdf_path) if args.format in ("pdf", "both") else None

    try:
        for identity in sorted(
            groups,
            key=lambda item: (item[0], item[1], item[2], item[3], item[4]),
        ):
            state, protein, start, end, sequence = identity
            series, warnings = build_series(groups[identity])
            if not series:
                skipped += 1
                warning_rows.append(
                    [state, protein, start, end, sequence, "; ".join(warnings)]
                )
                continue

            stem = safe_filename(f"{start}-{end}_{sequence}")
            fig = create_peptide_figure(identity, series, args.log_x)

            if args.format in ("png", "both"):
                state_dir = output_dir / safe_filename(state)
                state_dir.mkdir(parents=True, exist_ok=True)
                fig.savefig(state_dir / f"{stem}.png")
            if pdf_pages is not None:
                pdf_pages.savefig(fig)

            plt.close(fig)
            figures_generated += 1

            for metal, points in series.items():
                for point in points:
                    all_data.append((identity, metal, point))

            if warnings:
                warning_rows.append(
                    [state, protein, start, end, sequence, "; ".join(warnings)]
                )
            generated += 1
    finally:
        if pdf_pages is not None:
            pdf_pages.close()

    write_combined_data(output_dir / "all_peptides_metal_concentration_data.csv", all_data)

    if warning_rows:
        with (output_dir / "warnings.csv").open("w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["Protein State", "Protein", "Start", "End", "Sequence", "Warning"])
            writer.writerows(warning_rows)

    print(f"Input: {csv_path}")
    print(f"States: {', '.join(selected_states)}")
    print(f"Peptide-State groups generated: {generated}")
    print(f"Side-by-side figures generated: {figures_generated}")
    print(f"Skipped: {skipped}")
    print(f"Output directory: {output_dir}")
    if pdf_pages is not None:
        print(f"Combined PDF: {combined_pdf_path}")
    print(f"Combined data: {output_dir / 'all_peptides_metal_concentration_data.csv'}")


if __name__ == "__main__":
    main()
