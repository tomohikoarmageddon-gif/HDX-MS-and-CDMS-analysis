from __future__ import annotations

import argparse
import csv
import math
import os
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


FULL_D_GROUP_NAME = "Full-D"
PERCENT_MAX_D_OFFSET = 3


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Plot Full-D N3 back exchange from an HDExaminer peptide-pool CSV. "
            "Back exchange is calculated as 100 - Full-D %Max D."
        )
    )
    parser.add_argument("csv_path", type=Path, help="Charge-aligned peptide-pool CSV.")
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Output directory. Default: the same directory as the input CSV.",
    )
    parser.add_argument(
        "--state",
        default=None,
        help="Optional State filter, for example 'NaCl'.",
    )
    parser.add_argument(
        "--prefix",
        default=None,
        help="Output filename prefix. Default: input CSV stem.",
    )
    return parser.parse_args()


def to_float(value: str) -> float | None:
    if value == "":
        return None
    try:
        return float(value)
    except ValueError:
        return None


def mean(values: list[float]) -> float:
    return sum(values) / len(values)


def sample_sd(values: list[float]) -> float:
    if len(values) < 2:
        return 0.0
    value_mean = mean(values)
    variance = sum((value - value_mean) ** 2 for value in values) / (len(values) - 1)
    return math.sqrt(variance)


def find_fulld_percent_columns(top_header: list[str]) -> list[int]:
    columns: list[int] = []
    for start_column, label in enumerate(top_header):
        if label == FULL_D_GROUP_NAME:
            columns.append(start_column + PERCENT_MAX_D_OFFSET)
    return columns


def load_backexchange(csv_path: Path, state_filter: str | None) -> list[dict[str, object]]:
    with csv_path.open(newline="") as handle:
        rows = list(csv.reader(handle))

    if len(rows) < 2:
        raise ValueError("CSV must contain two header rows.")

    fulld_percent_columns = find_fulld_percent_columns(rows[0])
    if not fulld_percent_columns:
        raise ValueError("Could not find Full-D %Max D columns.")

    records: list[dict[str, object]] = []
    for row in rows[2:]:
        if state_filter is not None and row[0] != state_filter:
            continue

        fulld_percent_values = [
            value
            for column in fulld_percent_columns
            if column < len(row)
            for value in [to_float(row[column])]
            if value is not None
        ]
        if not fulld_percent_values:
            continue

        start = int(row[2])
        end = int(row[3])
        backexchange_values = [100.0 - value for value in fulld_percent_values]
        records.append(
            {
                "state": row[0],
                "protein": row[1],
                "start": start,
                "end": end,
                "midpoint": (start + end) / 2.0,
                "sequence": row[4],
                "charge": row[6],
                "max_d": row[7],
                "n": len(backexchange_values),
                "backexchange_mean": mean(backexchange_values),
                "backexchange_sd": sample_sd(backexchange_values),
                "backexchange_values": backexchange_values,
            }
        )
    return records


def write_summary_csv(path: Path, records: list[dict[str, object]]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "State",
                "Protein",
                "Start",
                "End",
                "Sequence",
                "Charge",
                "Max D",
                "Full-D n",
                "BX rank",
                "BackExchange mean (%)",
                "BackExchange SD (%)",
                "BackExchange replicate values (%)",
            ]
        )
        for record in records:
            writer.writerow(
                [
                    record["state"],
                    record["protein"],
                    record["start"],
                    record["end"],
                    record["sequence"],
                    record["charge"],
                    record["max_d"],
                    record["n"],
                    record.get("bx_rank", ""),
                    f"{record['backexchange_mean']:.3f}",
                    f"{record['backexchange_sd']:.3f}",
                    ";".join(f"{value:.3f}" for value in record["backexchange_values"]),
                ]
            )


def summarize(records: list[dict[str, object]]) -> dict[str, float]:
    values = [float(record["backexchange_mean"]) for record in records]
    return {
        "count": float(len(values)),
        "mean": mean(values),
        "min": min(values),
        "max": max(values),
    }


def plot_backexchange(path: Path, records: list[dict[str, object]], title_suffix: str) -> None:
    records = sorted(
        records,
        key=lambda record: (
            float(record["backexchange_mean"]),
            record["protein"],
            record["start"],
            record["end"],
        ),
    )
    for index, record in enumerate(records, start=1):
        record["bx_rank"] = index

    x_values = list(range(1, len(records) + 1))
    y_values = [float(record["backexchange_mean"]) for record in records]
    y_errors = [float(record["backexchange_sd"]) for record in records]
    summary = summarize(records)

    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 9,
            "axes.labelsize": 10,
            "axes.titlesize": 12,
            "axes.linewidth": 0.9,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "savefig.dpi": 300,
            "figure.dpi": 150,
        }
    )

    fig, (ax_position, ax_hist) = plt.subplots(
        2,
        1,
        figsize=(12, 7.5),
        gridspec_kw={"height_ratios": [2.25, 1.0]},
        constrained_layout=True,
    )

    ax_position.errorbar(
        x_values,
        y_values,
        yerr=y_errors,
        fmt="o",
        markersize=3.2,
        linewidth=0,
        elinewidth=0.75,
        capsize=1.8,
        color="#2f6da8",
        ecolor="#8fb3d9",
        alpha=0.82,
    )
    ax_position.set_title(f"Full-D Back Exchange Ranked by Peptide{title_suffix}")
    ax_position.set_xlabel("Peptide number (sorted by back exchange)")
    ax_position.set_ylabel("Back exchange (%)")
    ax_position.set_ylim(0, max(100, max(y_values) + 5))
    ax_position.grid(True, axis="y", color="#d9d9d9", linewidth=0.7)
    ax_position.spines["top"].set_visible(False)
    ax_position.spines["right"].set_visible(False)
    ax_position.text(
        0.01,
        0.98,
        (
            f"Peptides: {int(summary['count'])}\n"
            f"Mean: {summary['mean']:.1f}%\n"
            f"Range: {summary['min']:.1f}-{summary['max']:.1f}%"
        ),
        transform=ax_position.transAxes,
        va="top",
        ha="left",
        bbox={
            "boxstyle": "round,pad=0.35",
            "facecolor": "white",
            "edgecolor": "#cccccc",
            "linewidth": 0.8,
        },
    )

    hist_bins = list(range(0, 106, 5))
    ax_hist.hist(y_values, bins=hist_bins, color="#4e9b67", edgecolor="white", linewidth=0.7)
    ax_hist.set_title("Distribution")
    ax_hist.set_xlabel("Back exchange (%)")
    ax_hist.set_ylabel("Peptides")
    ax_hist.set_xlim(0, max(100, max(y_values) + 5))
    ax_hist.grid(True, axis="y", color="#e5e5e5", linewidth=0.7)
    ax_hist.spines["top"].set_visible(False)
    ax_hist.spines["right"].set_visible(False)

    fig.savefig(path)
    plt.close(fig)


def main() -> None:
    args = parse_args()
    csv_path = args.csv_path.expanduser()
    output_dir = args.output_dir or csv_path.parent
    prefix = args.prefix or csv_path.stem

    output_dir.mkdir(parents=True, exist_ok=True)

    records = load_backexchange(csv_path, args.state)
    if not records:
        raise SystemExit("No Full-D back exchange records were found.")

    state_suffix = f"_{args.state}" if args.state else ""
    title_suffix = f" ({args.state}, N3)" if args.state else " (N3)"
    png_path = output_dir / f"{prefix}{state_suffix}_FullD_backexchange_N3.png"
    pdf_path = output_dir / f"{prefix}{state_suffix}_FullD_backexchange_N3.pdf"
    summary_path = output_dir / f"{prefix}{state_suffix}_FullD_backexchange_N3_summary.csv"

    plot_backexchange(png_path, records, title_suffix)
    plot_backexchange(pdf_path, records, title_suffix)
    write_summary_csv(summary_path, records)

    summary = summarize(records)
    print(f"Records: {int(summary['count'])}")
    print(f"Mean back exchange: {summary['mean']:.3f}%")
    print(f"Range: {summary['min']:.3f}-{summary['max']:.3f}%")
    print(f"PNG: {png_path}")
    print(f"PDF: {pdf_path}")
    print(f"Summary CSV: {summary_path}")


if __name__ == "__main__":
    main()
