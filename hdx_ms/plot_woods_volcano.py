#!/usr/bin/env python3
"""Create WOODs-volcano hybrid plots from an HDExaminer PeptidePOOL CSV.

The geometry is a WOODs plot: each peptide is drawn from Start to End at
Delta HDX.  The color behaves like a volcano plot:

- gray: abs(Delta HDX) is inside the GUI Welch CI band
- gray: peptide-level Welch p value is >= alpha, even if outside the CI band
- red gradient: Delta HDX > 0 and p < alpha
- blue gradient: Delta HDX < 0 and p < alpha

The color scale is -log10(p), starting at -log10(alpha).  The Delta HDX sign
selects the hue: positive values use red, negative values use blue.
"""

from __future__ import annotations

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable

import plot_woods


def hybrid_significant(record: plot_woods.WoodsRecord, alpha: float) -> bool:
    return (
        record.significant
        and math.isfinite(record.p_value)
        and record.p_value < alpha
        and record.delta != 0
    )


def log_p(record: plot_woods.WoodsRecord, p_floor: float) -> float:
    p_value = min(max(record.p_value, p_floor), 1.0)
    return -math.log10(p_value)


def color_limit(
    record_groups: list[list[plot_woods.WoodsRecord]],
    alpha: float,
    p_floor: float,
    user_limit: float | None,
) -> float:
    if user_limit is not None and user_limit > 0:
        return user_limit
    values = [
        log_p(record, p_floor)
        for records in record_groups
        for record in records
        if hybrid_significant(record, alpha)
    ]
    threshold = -math.log10(alpha)
    limit = max([*values, threshold]) if values else threshold + 1.0
    return limit if limit > threshold else threshold + 1.0


def write_hybrid_statistics_csv(
    path: Path,
    records: list[plot_woods.WoodsRecord],
    alpha: float,
    p_floor: float,
) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "Control State",
                "Compare State",
                "Protein",
                "Start",
                "End",
                "Sequence",
                "Plot",
                "Timepoints (sec)",
                "Delta (Compare-Control)",
                "Welch p value",
                "-log10 p",
                "Delta direction",
                "GUI Welch CI limit",
                "Outside GUI CI",
                f"p < {alpha:g}",
                "WOODs-volcano significant",
            ]
        )
        for record in records:
            finite_p = math.isfinite(record.p_value) and record.p_value > 0
            log_p = -math.log10(max(record.p_value, p_floor)) if finite_p else ""
            direction = "positive" if record.delta > 0 else "negative" if record.delta < 0 else "zero"
            writer.writerow(
                [
                    record.control_state,
                    record.compare_state,
                    record.protein,
                    record.start,
                    record.end,
                    record.sequence,
                    record.plot,
                    ";".join(f"{item:g}" for item in record.timepoints),
                    f"{record.delta:.8g}",
                    "" if not finite_p else f"{record.p_value:.8g}",
                    "" if log_p == "" else f"{log_p:.8g}",
                    direction,
                    f"{record.confidence_limit:.8g}",
                    record.significant,
                    bool(math.isfinite(record.p_value) and record.p_value < alpha),
                    hybrid_significant(record, alpha),
                ]
            )


def residue_intervals_for_hybrid(
    records: list[plot_woods.WoodsRecord],
    alpha: float,
) -> list[tuple[int, int]]:
    residues = sorted(
        {
            residue
            for record in records
            if hybrid_significant(record, alpha)
            for residue in range(record.start, record.end + 1)
        }
    )
    return plot_woods.residue_intervals(residues)


def write_hybrid_residue_summary_csv(
    path: Path,
    records: list[plot_woods.WoodsRecord],
    alpha: float,
) -> None:
    groups: dict[tuple[str, str, str, str, tuple[float, ...]], list[plot_woods.WoodsRecord]] = defaultdict(list)
    for record in records:
        groups[
            (
                record.control_state,
                record.compare_state,
                record.protein,
                record.plot,
                record.timepoints,
            )
        ].append(record)

    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "Control State",
                "Compare State",
                "Protein",
                "Plot",
                "Timepoints (sec)",
                "Significant peptide count",
                "Significant residue count",
                "Significant residue ranges",
                "Positive peptide count",
                "Negative peptide count",
                "Minimum significant p value",
                "Maximum -log10 p",
            ]
        )
        for (control, compare, protein, plot_name, timepoints), group in sorted(groups.items()):
            hits = [record for record in group if hybrid_significant(record, alpha)]
            residues = sorted(
                {
                    residue
                    for record in hits
                    for residue in range(record.start, record.end + 1)
                }
            )
            intervals = plot_woods.residue_intervals(residues)
            log_values = [
                log_p(record, 1e-300)
                for record in hits
                if math.isfinite(record.p_value) and record.p_value > 0
            ]
            writer.writerow(
                [
                    control,
                    compare,
                    protein,
                    plot_name,
                    ";".join(f"{timepoint:g}" for timepoint in timepoints),
                    len(hits),
                    len(residues),
                    plot_woods.format_intervals(intervals),
                    sum(record.delta > 0 for record in hits),
                    sum(record.delta < 0 for record in hits),
                    "" if not hits else f"{min(record.p_value for record in hits):.8g}",
                    "" if not log_values else f"{max(log_values):.8g}",
                ]
            )


def plot_hybrid_records(
    records: list[plot_woods.WoodsRecord],
    output_base: Path,
    title: str,
    ylabel: str,
    alpha: float,
    formats: list[str],
    dpi: int,
    width: float,
    height: float,
    confidence_limit: plot_woods.ConfidenceLimit,
    color_norm: Normalize,
    positive_cmap,
    negative_cmap,
    p_floor: float,
    show_errorbars: bool,
    y_min: float | None,
    y_max: float | None,
    show_title: bool,
    show_axis_labels: bool,
    show_ci_label: bool,
    show_colorbar: bool,
) -> list[Path]:
    if not records:
        return []
    finite_extent = [
        abs(record.delta) + (record.propagated_sd if show_errorbars else 0.0)
        for record in records
        if math.isfinite(record.delta) and math.isfinite(record.propagated_sd)
    ]
    y_limit = max(finite_extent) * 1.15 if finite_extent else 1.0
    y_limit = max(y_limit, confidence_limit.limit * 1.25, 0.1)
    if (y_min is None) != (y_max is None):
        raise ValueError("Both y_min and y_max must be provided, or neither.")
    if y_min is not None and y_max is not None and y_min >= y_max:
        raise ValueError("y_min must be smaller than y_max.")

    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 10,
            "axes.labelsize": 11,
            "axes.titlesize": 12,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "savefig.dpi": dpi,
        }
    )
    fig, ax = plt.subplots(figsize=(width, height), constrained_layout=True)
    if confidence_limit.limit > 0:
        ax.axhspan(
            -confidence_limit.limit,
            confidence_limit.limit,
            color="#d9d9d9",
            alpha=0.35,
            lw=0,
            zorder=0,
        )
    for record in records:
        midpoint = (record.start + record.end) / 2
        if hybrid_significant(record, alpha):
            cmap = positive_cmap if record.delta > 0 else negative_cmap
            color = cmap(color_norm(log_p(record, p_floor)))
            linewidth = 2.3
        else:
            color = "#999999"
            linewidth = 1.35
        ax.plot(
            [record.start, record.end],
            [record.delta, record.delta],
            color=color,
            linewidth=linewidth,
            alpha=0.95,
            solid_capstyle="butt",
            zorder=3,
        )
        if show_errorbars and math.isfinite(record.propagated_sd):
            ax.errorbar(
                midpoint,
                record.delta,
                yerr=record.propagated_sd,
                fmt="o",
                color=color,
                ecolor="#555555",
                markersize=3.0,
                elinewidth=0.8,
                capsize=2.0,
                zorder=4,
            )

    ax.axhline(0, color="#444444", linewidth=1.0, linestyle="--", zorder=2)
    if confidence_limit.limit > 0:
        ax.axhline(confidence_limit.limit, color="#777777", linewidth=0.8, linestyle=":", zorder=2)
        ax.axhline(-confidence_limit.limit, color="#777777", linewidth=0.8, linestyle=":", zorder=2)
    if y_min is not None and y_max is not None:
        ax.set_ylim(y_min, y_max)
    else:
        ax.set_ylim(-y_limit, y_limit)
    if show_axis_labels:
        ax.set_xlabel("Residue position")
        ax.set_ylabel(ylabel)
    if show_title:
        ax.set_title(title)
    ax.grid(True, color="#dddddd", linewidth=0.7, zorder=1)
    ax.spines[["top", "right"]].set_visible(False)
    if show_ci_label:
        ax.text(
            0.99,
            0.98,
            f"GUI Welch {100 * (1 - alpha):.0f}% CI; p < {alpha:g}",
            transform=ax.transAxes,
            ha="right",
            va="top",
            fontsize=9,
            color="#555555",
        )
    if show_colorbar:
        has_positive = any(hybrid_significant(record, alpha) and record.delta > 0 for record in records)
        has_negative = any(hybrid_significant(record, alpha) and record.delta < 0 for record in records)
        if has_positive:
            positive_mappable = ScalarMappable(norm=color_norm, cmap=positive_cmap)
            positive_mappable.set_array([])
            colorbar = fig.colorbar(positive_mappable, ax=ax, fraction=0.032, pad=0.018)
            colorbar.set_label("-log10(Welch p), ΔHDX > 0")
        if has_negative:
            negative_mappable = ScalarMappable(norm=color_norm, cmap=negative_cmap)
            negative_mappable.set_array([])
            colorbar = fig.colorbar(negative_mappable, ax=ax, fraction=0.032, pad=0.070 if has_positive else 0.018)
            colorbar.set_label("-log10(Welch p), ΔHDX < 0")

    written = []
    for fmt in formats:
        out = output_base.with_suffix(f".{fmt}")
        fig.savefig(out, dpi=dpi)
        written.append(out)
    plt.close(fig)
    return written


def make_woods_volcano_plots(
    csv_path: Path,
    control_state: str,
    compare_states: list[str],
    value: str = "raw",
    plot_timepoints: list[str] | None = None,
    include_accumulated: bool = False,
    accumulated_timepoints: list[str] | None = None,
    output_dir: Path = Path("woods_volcano_output"),
    alpha: float = 0.01,
    formats: list[str] | None = None,
    dpi: int = 300,
    width: float = 8.0,
    height: float = 5.0,
    p_floor: float = 1e-300,
    color_max: float | None = None,
    show_errorbars: bool = False,
    y_min: float | None = None,
    y_max: float | None = None,
    show_title: bool = False,
    show_axis_labels: bool = False,
    show_ci_label: bool = False,
    show_colorbar: bool = True,
) -> list[Path]:
    normalization = plot_woods.normalize_mode(value)
    formats = formats or ["png", "pdf"]
    output_dir.mkdir(parents=True, exist_ok=True)
    pool = plot_woods.PeptidePool(csv_path)
    missing = [state for state in [control_state, *compare_states] if state not in pool.states]
    if missing:
        raise ValueError(
            "State was not found in CSV: "
            + ", ".join(missing)
            + ". Available: "
            + ", ".join(pool.states)
        )

    selected_timepoints = plot_woods.resolve_timepoints(pool, plot_timepoints or ["all"])
    accumulated_points = plot_woods.resolve_timepoints(
        pool, accumulated_timepoints or [f"{item:g}" for item in selected_timepoints]
    )
    written: list[Path] = []
    all_records: list[plot_woods.WoodsRecord] = []
    plot_jobs = []

    for compare_state in compare_states:
        ylabel = f"{compare_state} - {control_state} ({plot_woods.value_label(normalization)})"
        for timepoint in selected_timepoints:
            confidence_limit = plot_woods.gui_welch_confidence_limit(
                pool, control_state, compare_state, normalization, [timepoint], alpha, accumulated=False
            )
            records = plot_woods.build_records(
                pool, control_state, compare_state, normalization, [timepoint], alpha, False, confidence_limit
            )
            all_records.extend(records)
            base = output_dir / plot_woods.safe_name(
                f"woods_volcano_{compare_state}_vs_{control_state}_{timepoint:g}s_{normalization}"
            )
            title = f"WOODs-volcano | {compare_state} - {control_state} | {timepoint:g} sec"
            plot_jobs.append((records, base, title, ylabel, confidence_limit))

        if include_accumulated:
            confidence_limit = plot_woods.gui_welch_confidence_limit(
                pool, control_state, compare_state, normalization, accumulated_points, alpha, accumulated=True
            )
            records = plot_woods.build_records(
                pool, control_state, compare_state, normalization, accumulated_points, alpha, True, confidence_limit
            )
            all_records.extend(records)
            label = "_".join(f"{item:g}s" for item in accumulated_points)
            base = output_dir / plot_woods.safe_name(
                f"woods_volcano_{compare_state}_vs_{control_state}_accumulated_{label}_{normalization}"
            )
            title = f"WOODs-volcano | Accumulated | {compare_state} - {control_state}"
            ylabel = f"Σ({compare_state} - {control_state}) ({plot_woods.value_label(normalization)})"
            plot_jobs.append((records, base, title, ylabel, confidence_limit))

    limit = color_limit([job[0] for job in plot_jobs], alpha, p_floor, color_max)
    color_norm = Normalize(vmin=-math.log10(alpha), vmax=limit)
    positive_cmap = plt.get_cmap("Reds")
    negative_cmap = plt.get_cmap("Blues")

    for records, base, title, ylabel, confidence_limit in plot_jobs:
        written.extend(
            plot_hybrid_records(
                records,
                base,
                title,
                ylabel,
                alpha,
                formats,
                dpi,
                width,
                height,
                confidence_limit,
                color_norm,
                positive_cmap,
                negative_cmap,
                p_floor,
                show_errorbars,
                y_min,
                y_max,
                show_title,
                show_axis_labels,
                show_ci_label,
                show_colorbar,
            )
        )

    stats_path = output_dir / plot_woods.safe_name(
        f"woods_volcano_statistics_{normalization}.csv"
    )
    write_hybrid_statistics_csv(stats_path, all_records, alpha, p_floor)
    written.append(stats_path)
    summary_path = output_dir / plot_woods.safe_name(
        f"woods_volcano_significant_residue_ranges_{normalization}.csv"
    )
    write_hybrid_residue_summary_csv(summary_path, all_records, alpha)
    written.append(summary_path)
    return written


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", required=True, type=Path, help="PeptidePOOL CSV path.")
    parser.add_argument("--control-state", required=True, help="Control State name.")
    parser.add_argument("--compare-state", required=True, nargs="+", help="State name(s) to compare.")
    parser.add_argument("--value", default="raw", help="Y-axis value: #D/raw, theoretical, or full-d.")
    parser.add_argument("--timepoints", nargs="+", default=["all"], help="Timepoint(s), e.g. 180 or 180s. Use all for every timepoint.")
    parser.add_argument("--include-accumulated", action="store_true", help="Also make an accumulated WOODs-volcano plot.")
    parser.add_argument("--accumulated-timepoints", nargs="+", default=None, help="Timepoints used for accumulated Welch. Default: selected --timepoints.")
    parser.add_argument("--output-dir", type=Path, default=Path("woods_volcano_output"))
    parser.add_argument("--alpha", type=float, default=0.01, help="Welch p-value alpha.")
    parser.add_argument("--formats", nargs="+", default=["png", "pdf"], choices=["png", "pdf"])
    parser.add_argument("--dpi", type=int, default=300)
    parser.add_argument("--width", type=float, default=8.0)
    parser.add_argument("--height", type=float, default=5.0)
    parser.add_argument("--p-floor", type=float, default=1e-300, help="Minimum p value used for -log10 scaling.")
    parser.add_argument("--color-max", type=float, default=None, help="Manual maximum -log10(p) for colorbar.")
    parser.add_argument("--show-errorbars", action="store_true", help="Draw propagated SD error bars.")
    parser.add_argument("--y-min", type=float, default=None, help="Manual Y-axis minimum.")
    parser.add_argument("--y-max", type=float, default=None, help="Manual Y-axis maximum.")
    parser.add_argument("--show-title", action="store_true", help="Show graph title.")
    parser.add_argument("--show-axis-labels", action="store_true", help="Show X/Y axis labels.")
    parser.add_argument("--show-ci-label", action="store_true", help="Show CI/p-value text label.")
    parser.add_argument("--no-colorbar", action="store_true", help="Hide colorbar.")
    return parser


def main() -> None:
    args = build_parser().parse_args()
    written = make_woods_volcano_plots(
        csv_path=args.csv,
        control_state=args.control_state,
        compare_states=args.compare_state,
        value=args.value,
        plot_timepoints=args.timepoints,
        include_accumulated=args.include_accumulated,
        accumulated_timepoints=args.accumulated_timepoints,
        output_dir=args.output_dir,
        alpha=args.alpha,
        formats=args.formats,
        dpi=args.dpi,
        width=args.width,
        height=args.height,
        p_floor=args.p_floor,
        color_max=args.color_max,
        show_errorbars=args.show_errorbars,
        y_min=args.y_min,
        y_max=args.y_max,
        show_title=args.show_title,
        show_axis_labels=args.show_axis_labels,
        show_ci_label=args.show_ci_label,
        show_colorbar=not args.no_colorbar,
    )
    print("Wrote:")
    for path in written:
        print(path)


if __name__ == "__main__":
    main()
