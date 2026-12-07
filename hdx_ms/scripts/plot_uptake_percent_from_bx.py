from __future__ import annotations

import argparse
import csv
import math
import os
import re
import tempfile
from collections import defaultdict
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


STATE_STYLE = {
    "Protein State 1": {"color": "#333333", "marker": "o"},
    "CaCl2": {"color": "#cf4b3e", "marker": "s"},
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Plot peptide uptake as a percentage of the matching BX Full-D uptake. "
            "Charge-specific uptake values are normalized by the corresponding "
            "charge-specific BX Full-D mean before aggregation."
        )
    )
    parser.add_argument("uptake_csv", type=Path, help="HDExaminer uptake peptidePOOL CSV.")
    parser.add_argument("bx_csv", type=Path, help="HDExaminer BX peptidePool CSV.")
    parser.add_argument("--sequence", required=True, help="Exact peptide sequence.")
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Output directory. Default: the same directory as the uptake CSV.",
    )
    parser.add_argument(
        "--linear-x",
        action="store_true",
        help="Use a linear time axis instead of the default logarithmic axis.",
    )
    parser.add_argument(
        "--show",
        action="store_true",
        help="Display the plot interactively in addition to saving it.",
    )
    return parser.parse_args()


def mean(values: list[float]) -> float:
    return sum(values) / len(values)


def sample_sd(values: list[float]) -> float:
    if len(values) < 2:
        return 0.0
    value_mean = mean(values)
    return math.sqrt(
        sum((value - value_mean) ** 2 for value in values) / (len(values) - 1)
    )


def safe_filename(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", value).strip("_")


def load_csv(path: Path) -> list[list[str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.reader(handle))


def find_group_starts(top_header: list[str], label: str) -> list[int]:
    return [index for index, value in enumerate(top_header) if value == label]


def load_bx_fulld_means(
    bx_path: Path,
) -> tuple[dict[tuple[str, str, str, str, str], float], dict]:
    rows = load_csv(bx_path)
    if len(rows) < 2:
        raise ValueError("BX CSV must contain two header rows.")

    fulld_starts = find_group_starts(rows[0], "Full-D")
    if not fulld_starts:
        raise ValueError("No Full-D groups were found in the BX CSV.")

    fulld_means: dict[tuple[str, str, str, str, str], float] = {}
    fulld_replicates: dict[tuple[str, str, str, str, str], list[float]] = {}
    for row in rows[2:]:
        if len(row) < 6:
            continue
        values = [
            float(row[start + 2])
            for start in fulld_starts
            if start + 2 < len(row) and row[start + 2] != ""
        ]
        if not values:
            continue
        key = (row[0], row[1], row[2], row[3], row[5])
        fulld_means[key] = mean(values)
        fulld_replicates[key] = values

    return fulld_means, fulld_replicates


def load_normalized_uptake(
    uptake_path: Path,
    sequence: str,
    fulld_means: dict[tuple[str, str, str, str, str], float],
) -> tuple[
    dict[str, dict[float, list[float]]],
    tuple[str, str, str],
    list[dict[str, object]],
]:
    rows = load_csv(uptake_path)
    if len(rows) < 2:
        raise ValueError("Uptake CSV must contain two header rows.")

    group_starts: dict[float, list[int]] = defaultdict(list)
    for start, label in enumerate(rows[0]):
        match = re.fullmatch(r"([0-9.]+)s", label)
        if match:
            group_starts[float(match.group(1))].append(start)
    if not group_starts:
        raise ValueError("No timepoint groups were found in the uptake CSV.")

    matching_rows = [row for row in rows[2:] if len(row) > 6 and row[4] == sequence]
    if not matching_rows:
        raise ValueError(f"Sequence was not found in the uptake CSV: {sequence}")

    identities = {(row[1], row[2], row[3]) for row in matching_rows}
    if len(identities) != 1:
        raise ValueError(f"Sequence matched multiple peptide ranges: {sorted(identities)}")
    protein, start_residue, end_residue = next(iter(identities))

    normalized: dict[str, dict[float, list[float]]] = defaultdict(
        lambda: defaultdict(list)
    )
    detail_rows: list[dict[str, object]] = []
    charges_without_fulld = set()

    for row in matching_rows:
        state = row[0]
        charge = row[6]
        bx_key = (protein, start_residue, end_residue, sequence, charge)
        fulld_mean = fulld_means.get(bx_key)
        if fulld_mean is None:
            charges_without_fulld.add(charge)
            continue

        for timepoint, starts in group_starts.items():
            values = [
                float(row[group_start + 2])
                for group_start in starts
                if group_start + 2 < len(row) and row[group_start + 2] != ""
            ]
            for replicate_index, uptake in enumerate(values, start=1):
                uptake_percent = uptake / fulld_mean * 100.0
                normalized[state][timepoint].append(uptake_percent)
                detail_rows.append(
                    {
                        "state": state,
                        "protein": protein,
                        "start": start_residue,
                        "end": end_residue,
                        "sequence": sequence,
                        "charge": charge,
                        "timepoint": timepoint,
                        "replicate": replicate_index,
                        "uptake_d": uptake,
                        "bx_fulld_mean_d": fulld_mean,
                        "uptake_percent": uptake_percent,
                    }
                )

    if not normalized:
        raise ValueError(
            "The peptide was found, but no matching Charge row contained BX Full-D values."
        )
    if charges_without_fulld:
        print(
            "Skipped Charge row(s) without BX Full-D uptake: "
            + ", ".join(sorted(charges_without_fulld))
        )

    return normalized, (protein, start_residue, end_residue), detail_rows


def write_summary_csv(
    path: Path,
    normalized: dict[str, dict[float, list[float]]],
) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            ["State", "Time (sec)", "N", "Mean uptake (% BX Full-D)", "SD (%)"]
        )
        for state in sorted(normalized):
            for timepoint in sorted(normalized[state]):
                values = normalized[state][timepoint]
                writer.writerow(
                    [
                        state,
                        f"{timepoint:g}",
                        len(values),
                        f"{mean(values):.4f}",
                        f"{sample_sd(values):.4f}",
                    ]
                )


def write_detail_csv(path: Path, detail_rows: list[dict[str, object]]) -> None:
    fieldnames = [
        "state",
        "protein",
        "start",
        "end",
        "sequence",
        "charge",
        "timepoint",
        "replicate",
        "uptake_d",
        "bx_fulld_mean_d",
        "uptake_percent",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(detail_rows)


def plot_uptake(
    output_path: Path,
    sequence: str,
    identity: tuple[str, str, str],
    normalized: dict[str, dict[float, list[float]]],
    linear_x: bool,
) -> None:
    protein, start_residue, end_residue = identity
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 9,
            "axes.labelsize": 10,
            "axes.titlesize": 11,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "legend.fontsize": 9,
            "savefig.dpi": 300,
        }
    )

    fig, ax = plt.subplots(figsize=(6.8, 4.8), constrained_layout=True)
    fallback_colors = ["#333333", "#cf4b3e", "#3478b8", "#4e9b67"]

    for index, state in enumerate(sorted(normalized)):
        timepoints = sorted(normalized[state])
        means = [mean(normalized[state][timepoint]) for timepoint in timepoints]
        errors = [sample_sd(normalized[state][timepoint]) for timepoint in timepoints]
        style = STATE_STYLE.get(
            state,
            {"color": fallback_colors[index % len(fallback_colors)], "marker": "o"},
        )
        ax.errorbar(
            timepoints,
            means,
            yerr=errors,
            label=state,
            color=style["color"],
            marker=style["marker"],
            markersize=5,
            linewidth=1.5,
            elinewidth=1,
            capsize=3,
        )

    if not linear_x:
        ax.set_xscale("log")
    all_timepoints = sorted(
        {
            timepoint
            for state_values in normalized.values()
            for timepoint in state_values
        }
    )
    ax.set_xticks(all_timepoints)
    ax.set_xticklabels([f"{timepoint:g}" for timepoint in all_timepoints])
    ax.set_xlabel("Labeling time (sec)")
    ax.set_ylabel("Deuterium uptake (% BX Full-D)")
    ax.set_title(f"{sequence} ({start_residue}-{end_residue})")
    ax.grid(True, color="#dddddd", linewidth=0.7, alpha=0.85)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(frameon=False)
    fig.savefig(output_path)

    if output_path.suffix.lower() == ".png":
        fig.savefig(output_path.with_suffix(".pdf"))
    plt.close(fig)


def main() -> None:
    args = parse_args()
    uptake_path = args.uptake_csv.expanduser()
    bx_path = args.bx_csv.expanduser()
    output_dir = args.output_dir or uptake_path.parent
    output_dir.mkdir(parents=True, exist_ok=True)

    fulld_means, fulld_replicates = load_bx_fulld_means(bx_path)
    normalized, identity, detail_rows = load_normalized_uptake(
        uptake_path, args.sequence, fulld_means
    )

    protein, start_residue, end_residue = identity
    stem = safe_filename(
        f"{uptake_path.stem}_{start_residue}-{end_residue}_{args.sequence}_uptake_percent"
    )
    png_path = output_dir / f"{stem}.png"
    summary_path = output_dir / f"{stem}_summary.csv"
    detail_path = output_dir / f"{stem}_detail.csv"

    plot_uptake(png_path, args.sequence, identity, normalized, args.linear_x)
    write_summary_csv(summary_path, normalized)
    write_detail_csv(detail_path, detail_rows)

    print(f"Peptide: {protein} {start_residue}-{end_residue} {args.sequence}")
    print(f"PNG: {png_path}")
    print(f"PDF: {png_path.with_suffix('.pdf')}")
    print(f"Summary CSV: {summary_path}")
    print(f"Detail CSV: {detail_path}")

    if args.show:
        plt.show()


if __name__ == "__main__":
    main()
