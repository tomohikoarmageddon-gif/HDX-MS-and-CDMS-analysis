from __future__ import annotations

import argparse
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import ScalarFormatter
import pandas as pd


STATE_ORDER = [
    "WT",
    "WT_Ca2++",
    "D561A",
    "D561A_Ca2++",
    "E564A",
    "E564A_Ca2++",
]

STATE_STYLE = {
    "WT": {"color": "#111111", "marker": "o"},
    "WT_Ca2++": {"color": "#4C78A8", "marker": "s"},
    "D561A": {"color": "#D55E00", "marker": "^"},
    "D561A_Ca2++": {"color": "#DD8452", "marker": "D"},
    "E564A": {"color": "#009E73", "marker": "v"},
    "E564A_Ca2++": {"color": "#55A868", "marker": "P"},
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Create HDX uptake plots grouped by sequence."
    )
    parser.add_argument("csv_path", type=Path, help="Input CSV exported from HDExaminer.")
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("output/hdx_uptake_plots"),
        help="Directory for generated figures.",
    )
    return parser.parse_args()


def setup_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8,
            "axes.labelsize": 9,
            "axes.titlesize": 8.5,
            "axes.linewidth": 0.8,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "xtick.major.width": 0.8,
            "ytick.major.width": 0.8,
            "xtick.major.size": 3,
            "ytick.major.size": 3,
            "legend.frameon": False,
            "legend.fontsize": 8,
            "savefig.dpi": 300,
            "figure.dpi": 300,
        }
    )


def slugify(value: str) -> str:
    slug = re.sub(r"[^A-Za-z0-9]+", "_", value).strip("_")
    return slug or "sequence"


def load_data(csv_path: Path) -> pd.DataFrame:
    df = pd.read_csv(csv_path)
    numeric_columns = ["Start", "End", "Deut Time (sec)", "#D", "Stddev"]
    for column in numeric_columns:
        df[column] = pd.to_numeric(df[column], errors="coerce")
    df = df.dropna(subset=["Protein State", "Sequence", "Deut Time (sec)", "#D"])
    return df


def ordered_states(states: list[str]) -> list[str]:
    known = [state for state in STATE_ORDER if state in states]
    extra = sorted(set(states) - set(known))
    return known + extra


def sequence_label(group: pd.DataFrame) -> str:
    starts = group["Start"].dropna().astype(int)
    ends = group["End"].dropna().astype(int)
    if starts.empty or ends.empty:
        return group["Sequence"].iloc[0]
    return f"{group['Sequence'].iloc[0]} ({starts.min()}-{ends.max()})"


def build_figure(group: pd.DataFrame) -> plt.Figure:
    plot_group = group[group["Deut Time (sec)"] > 0].copy()
    label = sequence_label(group)
    fig, ax = plt.subplots(figsize=(4.4, 2.6), constrained_layout=True)

    for state in ordered_states(plot_group["Protein State"].dropna().unique().tolist()):
        state_df = plot_group[plot_group["Protein State"] == state].sort_values(
            "Deut Time (sec)"
        )
        style = STATE_STYLE.get(state, {"color": "#666666", "marker": "o"})
        ax.errorbar(
            state_df["Deut Time (sec)"],
            state_df["#D"],
            yerr=state_df["Stddev"].fillna(0),
            color=style["color"],
            marker=style["marker"],
            markersize=4,
            linewidth=1.3,
            elinewidth=0.9,
            capsize=2,
            capthick=0.9,
            label=state,
        )

    x_values = sorted(plot_group["Deut Time (sec)"].dropna().unique().tolist())
    y_max = (plot_group["#D"] + plot_group["Stddev"].fillna(0)).max()

    ax.set_title(label, loc="left", pad=6)
    ax.set_xlabel("Deut Time (sec)")
    ax.set_ylabel("#D")
    ax.set_xscale("log", base=10)
    ax.set_xticks(x_values)
    ax.xaxis.set_major_formatter(ScalarFormatter())
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    ax.set_ylim(bottom=-0.05, top=max(0.25, y_max * 1.12))
    ax.grid(False)
    ax.margins(x=0.05, y=0.08)
    ax.tick_params(direction="out")
    handles, labels = ax.get_legend_handles_labels()
    if handles:
        ax.legend(
            handles,
            labels,
            loc="upper left",
            bbox_to_anchor=(1.02, 1.0),
            borderaxespad=0,
            handlelength=2.0,
        )
    return fig


def plot_sequence(group: pd.DataFrame, output_dir: Path) -> Path:
    sequence = group["Sequence"].iloc[0]
    fig = build_figure(group)
    filename = slugify(sequence)
    png_path = output_dir / f"{filename}.png"
    pdf_path = output_dir / f"{filename}.pdf"
    fig.savefig(png_path, bbox_inches="tight", transparent=False)
    fig.savefig(pdf_path, bbox_inches="tight", transparent=False)
    plt.close(fig)
    return pdf_path


def main() -> None:
    args = parse_args()
    output_dir = args.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    setup_style()

    df = load_data(args.csv_path)
    pdf_paths: list[Path] = []
    for _, group in df.groupby("Sequence", sort=True):
        pdf_paths.append(plot_sequence(group.copy(), output_dir))

    combined_pdf = output_dir / "all_sequences.pdf"
    with PdfPages(combined_pdf) as pdf:
        for _, group in df.groupby("Sequence", sort=True):
            fig = build_figure(group.copy())
            pdf.savefig(fig, bbox_inches="tight")
            plt.close(fig)

    print(f"Created {df['Sequence'].nunique()} sequence figures in {output_dir}")
    print(f"Combined PDF: {combined_pdf}")


if __name__ == "__main__":
    main()
