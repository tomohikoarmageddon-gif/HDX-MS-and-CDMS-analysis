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
except ModuleNotFoundError as exc:
    raise SystemExit(
        "matplotlib is required. Install it with: python3 -m pip install matplotlib"
    ) from exc


NON_METAL_TIMEPOINT = 10.0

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
            "Plot 180-second deuterium uptake against metal-ion concentration. "
            "HDExaminer timepoints are converted to the configured CaCl2/MgCl2 concentrations."
        )
    )
    parser.add_argument("csv_path", type=Path, help="HDExaminer SummaryTable CSV.")
    peptide = parser.add_mutually_exclusive_group()
    peptide.add_argument("--sequence", help="Exact peptide sequence to plot.")
    peptide.add_argument(
        "--start-end",
        nargs=2,
        type=int,
        metavar=("START", "END"),
        help="Peptide residue range to plot.",
    )
    parser.add_argument(
        "--state",
        default="AA8_Full_control",
        help="Protein State to plot. Default: AA8_Full_control.",
    )
    parser.add_argument(
        "--list-peptides",
        action="store_true",
        help="Print available peptides for the selected State and exit.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Output directory. Default: the same directory as the input CSV.",
    )
    parser.add_argument(
        "--linear-x",
        action="store_true",
        help="Use a linear concentration axis instead of the default symmetric-log axis.",
    )
    return parser.parse_args()


def to_float(value: str | None, default: float = 0.0) -> float:
    if value in (None, "", "n/a", "N/A"):
        return default
    return float(value)


def load_rows(csv_path: Path) -> list[dict[str, str]]:
    with csv_path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def peptide_identity(row: dict[str, str]) -> tuple[int, int, str]:
    return int(row["Start"]), int(row["End"]), row["Sequence"]


def available_peptides(
    rows: list[dict[str, str]], state: str
) -> list[tuple[int, int, str]]:
    return sorted(
        {
            peptide_identity(row)
            for row in rows
            if row["Protein State"] == state
        },
        key=lambda item: (item[0], item[1], item[2]),
    )


def select_peptide(
    rows: list[dict[str, str]],
    state: str,
    sequence: str | None,
    start_end: list[int] | None,
) -> tuple[list[dict[str, str]], tuple[int, int, str]]:
    state_rows = [row for row in rows if row["Protein State"] == state]
    if not state_rows:
        states = sorted({row["Protein State"] for row in rows})
        raise SystemExit(f"State not found: {state}. Available States: {', '.join(states)}")

    peptides = available_peptides(rows, state)
    if sequence is not None:
        matches = [peptide for peptide in peptides if peptide[2] == sequence]
    elif start_end is not None:
        start, end = start_end
        matches = [
            peptide for peptide in peptides if peptide[0] == start and peptide[1] == end
        ]
    else:
        raise SystemExit("Specify --sequence or --start-end, or use --list-peptides.")

    if not matches:
        raise SystemExit("No matching peptide was found.")
    if len(matches) > 1:
        formatted = ", ".join(f"{start}-{end} {seq}" for start, end, seq in matches)
        raise SystemExit(f"Multiple peptides matched: {formatted}")

    selected = matches[0]
    selected_rows = [
        row for row in state_rows if peptide_identity(row) == selected
    ]
    return selected_rows, selected


def build_series(
    peptide_rows: list[dict[str, str]]
) -> dict[str, list[dict[str, float]]]:
    rows_by_timepoint = {
        to_float(row["Deut Time (sec)"]): row for row in peptide_rows
    }
    baseline = rows_by_timepoint.get(NON_METAL_TIMEPOINT)
    if baseline is None:
        raise SystemExit("The non-metal timepoint (10 sec) is missing for this peptide.")

    baseline_point = {
        "concentration": 0.0,
        "uptake": to_float(baseline["#D"]),
        "stddev": to_float(baseline.get("Stddev")),
    }

    series: dict[str, list[dict[str, float]]] = {}
    for metal, mapping in METAL_TIMEPOINTS.items():
        points = [baseline_point.copy()]
        for timepoint, concentration in mapping.items():
            row = rows_by_timepoint.get(timepoint)
            if row is None:
                continue
            points.append(
                {
                    "concentration": concentration,
                    "uptake": to_float(row["#D"]),
                    "stddev": to_float(row.get("Stddev")),
                }
            )
        series[metal] = sorted(points, key=lambda point: point["concentration"])
    return series


def safe_filename(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", value).strip("_")


def write_summary(
    path: Path,
    state: str,
    peptide: tuple[int, int, str],
    series: dict[str, list[dict[str, float]]],
) -> None:
    start, end, sequence = peptide
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "Protein State",
                "Start",
                "End",
                "Sequence",
                "Metal",
                "Concentration (mM)",
                "D uptake (#D)",
                "Stddev",
                "Labeling time (sec)",
            ]
        )
        for metal, points in series.items():
            for point in points:
                writer.writerow(
                    [
                        state,
                        start,
                        end,
                        sequence,
                        metal,
                        point["concentration"],
                        point["uptake"],
                        point["stddev"],
                        180,
                    ]
                )


def plot_series(
    path: Path,
    state: str,
    peptide: tuple[int, int, str],
    series: dict[str, list[dict[str, float]]],
    linear_x: bool,
) -> None:
    start, end, sequence = peptide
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

    fig, ax = plt.subplots(figsize=(7.2, 4.8), constrained_layout=True)

    for metal in ("CaCl2", "MgCl2"):
        points = series[metal]
        concentrations = [point["concentration"] for point in points]
        uptake = [point["uptake"] for point in points]
        stddev = [point["stddev"] for point in points]
        style = METAL_STYLE[metal]
        ax.errorbar(
            concentrations,
            uptake,
            yerr=stddev,
            label=metal,
            color=style["color"],
            marker=style["marker"],
            markersize=5,
            linewidth=1.5,
            elinewidth=1,
            capsize=3,
        )

    if not linear_x:
        ax.set_xscale("symlog", linthresh=0.01, linscale=0.7, base=10)

    all_concentrations = sorted(
        {
            point["concentration"]
            for points in series.values()
            for point in points
        }
    )
    ax.set_xticks(all_concentrations)
    ax.set_xticklabels(
        ["0\n(non-metal)" if value == 0 else f"{value:g}" for value in all_concentrations]
    )
    ax.set_xlabel("Metal ion concentration (mM)")
    ax.set_ylabel("Deuterium uptake (#D)")
    ax.set_title(
        f"{sequence} ({start}-{end})\n180 s labeling, {state}"
    )
    ax.grid(True, color="#dddddd", linewidth=0.7, alpha=0.85)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(frameon=False)
    fig.savefig(path)
    plt.close(fig)


def main() -> None:
    args = parse_args()
    csv_path = args.csv_path.expanduser()
    if not csv_path.exists():
        raise SystemExit(f"Input CSV does not exist: {csv_path}")

    rows = load_rows(csv_path)
    if args.list_peptides:
        for start, end, sequence in available_peptides(rows, args.state):
            print(f"{start}-{end}\t{sequence}")
        return

    peptide_rows, peptide = select_peptide(
        rows, args.state, args.sequence, args.start_end
    )
    series = build_series(peptide_rows)

    output_dir = args.output_dir or csv_path.parent
    output_dir.mkdir(parents=True, exist_ok=True)

    start, end, sequence = peptide
    stem = safe_filename(
        f"{csv_path.stem}_{args.state}_{start}-{end}_{sequence}_metal_concentration"
    )
    png_path = output_dir / f"{stem}.png"
    pdf_path = output_dir / f"{stem}.pdf"
    summary_path = output_dir / f"{stem}_data.csv"

    plot_series(png_path, args.state, peptide, series, args.linear_x)
    plot_series(pdf_path, args.state, peptide, series, args.linear_x)
    write_summary(summary_path, args.state, peptide, series)

    print(f"Peptide: {start}-{end} {sequence}")
    print(f"State: {args.state}")
    print(f"PNG: {png_path}")
    print(f"PDF: {pdf_path}")
    print(f"Data CSV: {summary_path}")


if __name__ == "__main__":
    main()
