#!/usr/bin/env python3
"""Create WOODs plots from an HDExaminer PeptidePOOL CSV.

The script accepts a PeptidePOOL CSV, a control State, comparison State(s), a
y-axis value mode (#D, theoretical correction, or Full-D correction), selected
timepoints, and an optional accumulated plot.  The gray band and significance
cutoff follow the GUI's Welch confidence-limit calculation from global RMS SD.

Requires:
    pip install matplotlib
"""

from __future__ import annotations

import argparse
import csv
import math
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError as exc:
    raise SystemExit(
        "matplotlib is required. Install it with: python3 -m pip install matplotlib"
    ) from exc

try:
    from scipy import stats as scipy_stats
except ImportError:
    scipy_stats = None


NORMALIZATION_ALIASES = {
    "#d": "raw",
    "d": "raw",
    "raw": "raw",
    "raw-d": "raw",
    "theoretical": "theoretical_percent",
    "theoretical_percent": "theoretical_percent",
    "theoretical-percent": "theoretical_percent",
    "max-d": "theoretical_percent",
    "full-d": "fulld_percent",
    "full_d": "fulld_percent",
    "fulld": "fulld_percent",
    "fulld_percent": "fulld_percent",
    "full-d-percent": "fulld_percent",
}


@dataclass(frozen=True, order=True)
class Peptide:
    protein: str
    start: int
    end: int
    sequence: str

    @property
    def theoretical_max_d(self) -> int:
        residues = [char for char in self.sequence.upper() if "A" <= char <= "Z"]
        exchangeable = residues[2:]
        return max(1, len(exchangeable) - exchangeable.count("P"))


@dataclass(frozen=True)
class WoodsRecord:
    control_state: str
    compare_state: str
    protein: str
    start: int
    end: int
    sequence: str
    plot: str
    timepoints: tuple[float, ...]
    control_mean: float
    control_sd: float
    control_n: int
    compare_mean: float
    compare_sd: float
    compare_n: int
    delta: float
    propagated_sd: float
    welch_t: float
    welch_df: float
    p_value: float
    confidence_limit: float
    significant: bool


@dataclass(frozen=True)
class ConfidenceLimit:
    limit: float
    df: float
    standard_error: float
    critical_value: float
    rule: str


class PeptidePool:
    def __init__(self, path: Path):
        self.path = Path(path)
        with self.path.open(newline="", encoding="utf-8-sig") as handle:
            self.rows = list(csv.reader(handle))
        if len(self.rows) < 3:
            raise ValueError("PeptidePOOL CSV must contain headers and data.")

        header_index = self._find_header_index()
        top_header_index = self._find_top_header_index(header_index)
        self.top_header = self.rows[top_header_index]
        self.header = self.rows[header_index]
        self.data_rows = self.rows[header_index + 1 :]
        self.timepoint_starts: dict[float, list[int]] = defaultdict(list)
        self.fulld_starts: list[int] = []

        for index, label in enumerate(self.top_header):
            cleaned = label.strip()
            match = re.fullmatch(r"([0-9.]+)s", cleaned)
            if match:
                self.timepoint_starts[float(match.group(1))].append(index)
            elif cleaned == "Full-D":
                self.fulld_starts.append(index)
        if not self.timepoint_starts:
            raise ValueError("No timepoint columns were found.")

        self.states: list[str] = []
        self.peptides: list[Peptide] = []
        self.values: dict[tuple[str, Peptide, float], list[tuple[float, float | None]]] = defaultdict(list)
        self.fulld_values: dict[tuple[str, Peptide], list[float]] = defaultdict(list)
        self._parse()

    def _find_header_index(self) -> int:
        for index, row in enumerate(self.rows):
            if len(row) >= 5 and row[0] == "State" and row[2] == "Start":
                return index
        raise ValueError("PeptidePOOL header row was not found.")

    def _find_top_header_index(self, header_index: int) -> int:
        for index in range(header_index - 1, -1, -1):
            labels = [cell.strip() for cell in self.rows[index]]
            if "Full-D" in labels or any(re.fullmatch(r"([0-9.]+)s", label) for label in labels):
                return index
        return max(0, header_index - 1)

    def _parse(self) -> None:
        states = set()
        peptides = set()
        for row in self.data_rows:
            if len(row) < 8 or not row[4]:
                continue
            try:
                state = row[0].strip()
                peptide = Peptide(row[1].strip(), int(float(row[2])), int(float(row[3])), row[4].strip())
            except ValueError:
                continue
            states.add(state)
            peptides.add(peptide)

            full_d = [
                float(row[start + 2])
                for start in self.fulld_starts
                if start + 2 < len(row) and row[start + 2] != ""
            ]
            denominator = mean(full_d) if full_d else None
            if full_d:
                self.fulld_values[(state, peptide)].extend(full_d)

            for timepoint, starts in self.timepoint_starts.items():
                observed = [
                    float(row[start + 2])
                    for start in starts
                    if start + 2 < len(row) and row[start + 2] != ""
                ]
                self.values[(state, peptide, timepoint)].extend(
                    (value, denominator) for value in observed
                )
        self.states = sorted(states)
        self.peptides = sorted(peptides)

    @property
    def timepoints(self) -> list[float]:
        return sorted(self.timepoint_starts)

    def measurements(self, state: str, peptide: Peptide, timepoint: float, normalization: str) -> list[float]:
        pairs = self.values.get((state, peptide, timepoint), [])
        if normalization == "fulld_percent":
            return [
                value / denominator * 100.0
                for value, denominator in pairs
                if denominator is not None and denominator > 0
            ]
        if normalization == "theoretical_percent":
            return [value / peptide.theoretical_max_d * 100.0 for value, _ in pairs]
        return [value for value, _ in pairs]


def mean(values: list[float]) -> float:
    return sum(values) / len(values)


def sample_sd(values: list[float]) -> float:
    if len(values) < 2:
        return 0.0
    center = mean(values)
    return math.sqrt(sum((value - center) ** 2 for value in values) / (len(values) - 1))


def normalize_mode(value: str) -> str:
    key = value.strip().lower()
    if key not in NORMALIZATION_ALIASES:
        valid = ", ".join(sorted(NORMALIZATION_ALIASES))
        raise ValueError(f"Unknown y-axis value '{value}'. Valid aliases: {valid}")
    return NORMALIZATION_ALIASES[key]


def value_label(normalization: str) -> str:
    if normalization == "fulld_percent":
        return "% Full-D"
    if normalization == "theoretical_percent":
        return "% theoretical MaxD"
    return "#D"


def parse_timepoint_token(token: str) -> float:
    text = token.strip().lower().replace("sec", "s").replace("second", "s")
    if text.endswith("s"):
        text = text[:-1]
    return float(text)


def resolve_timepoints(pool: PeptidePool, tokens: list[str]) -> list[float]:
    if not tokens or any(token.lower() == "all" for token in tokens):
        return list(pool.timepoints)
    requested = [parse_timepoint_token(token) for token in tokens]
    resolved = []
    for value in requested:
        match = min(pool.timepoints, key=lambda item: abs(item - value))
        if abs(match - value) > 1e-6:
            raise ValueError(
                f"Timepoint {value:g}s was not found. Available: "
                + ", ".join(f"{item:g}s" for item in pool.timepoints)
            )
        resolved.append(match)
    return sorted(dict.fromkeys(resolved))


def finite_values(values: Iterable[float]) -> list[float]:
    return [float(value) for value in values if math.isfinite(float(value))]


def normal_two_sided_p(z: float) -> float:
    return math.erfc(abs(z) / math.sqrt(2.0))


def t_pdf(x: float, df: float) -> float:
    coeff = math.exp(
        math.lgamma((df + 1.0) / 2.0)
        - math.lgamma(df / 2.0)
        - 0.5 * math.log(df * math.pi)
    )
    return coeff * (1.0 + (x * x) / df) ** (-(df + 1.0) / 2.0)


def t_two_sided_p(t_value: float, df: float) -> float:
    if scipy_stats is not None:
        return float(2 * scipy_stats.t.sf(abs(t_value), df))
    x = abs(t_value)
    if not math.isfinite(x) or not math.isfinite(df) or df <= 0:
        return normal_two_sided_p(x)
    if x == 0:
        return 1.0
    if x > 80:
        return 0.0
    n = min(max(int(x * 400), 800), 20000)
    if n % 2:
        n += 1
    h = x / n
    total = t_pdf(0.0, df) + t_pdf(x, df)
    odd = 0.0
    even = 0.0
    for index in range(1, n):
        value = t_pdf(index * h, df)
        if index % 2:
            odd += value
        else:
            even += value
    integral = h / 3.0 * (total + 4.0 * odd + 2.0 * even)
    survival = max(0.0, 0.5 - integral)
    return min(1.0, 2.0 * survival)


def t_critical_two_sided(alpha: float, df: float) -> float:
    if scipy_stats is not None:
        return float(scipy_stats.t.ppf(1 - alpha / 2, df))
    if not math.isfinite(df) or df <= 0:
        # Normal approximation.
        low = 0.0
        high = 12.0
        for _ in range(80):
            mid = (low + high) / 2.0
            if normal_two_sided_p(mid) > alpha:
                low = mid
            else:
                high = mid
        return high
    low = 0.0
    high = 12.0
    while t_two_sided_p(high, df) > alpha and high < 200:
        high *= 2.0
    for _ in range(80):
        mid = (low + high) / 2.0
        if t_two_sided_p(mid, df) > alpha:
            low = mid
        else:
            high = mid
    return high


def rms(values: list[float]) -> float:
    return math.sqrt(sum(value**2 for value in values) / len(values))


def state_rms_sd(
    pool: PeptidePool,
    state: str,
    normalization: str,
    timepoints: list[float],
) -> tuple[float, int, int]:
    sds: list[float] = []
    replicate_counts: list[int] = []
    for peptide in pool.peptides:
        for timepoint in timepoints:
            values = finite_values(pool.measurements(state, peptide, timepoint, normalization))
            if len(values) < 2:
                continue
            sds.append(sample_sd(values))
            replicate_counts.append(len(values))
    if not sds:
        raise ValueError(f"RMS SD could not be calculated for {state}.")
    replicate_n = max(set(replicate_counts), key=replicate_counts.count)
    return rms(sds), len(sds), replicate_n


def satterthwaite_from_components(
    standard_errors_squared: list[float],
    component_dfs: list[float],
) -> float:
    numerator = sum(standard_errors_squared) ** 2
    denominator = sum(
        (u2**2) / df
        for u2, df in zip(standard_errors_squared, component_dfs)
        if df > 0
    )
    if denominator == 0:
        return math.inf
    return numerator / denominator


def gui_welch_confidence_limit(
    pool: PeptidePool,
    control_state: str,
    compare_state: str,
    normalization: str,
    timepoints: list[float],
    alpha: float,
    accumulated: bool,
) -> ConfidenceLimit:
    # The GUI estimates the state-level RMS SD from all available timepoints,
    # then applies that global uncertainty to each WOODs page.
    rms_a, _, n_a = state_rms_sd(pool, control_state, normalization, pool.timepoints)
    rms_b, _, n_b = state_rms_sd(pool, compare_state, normalization, pool.timepoints)
    if n_a < 2 or n_b < 2:
        raise ValueError("Replicate N must be at least 2.")
    u_a_squared = rms_a**2 / n_a
    u_b_squared = rms_b**2 / n_b
    df_a = n_a - 1
    df_b = n_b - 1
    components = [u_a_squared, u_b_squared]
    dfs = [df_a, df_b]
    standard_error = math.sqrt(sum(components))
    df = satterthwaite_from_components(components, dfs)
    if accumulated:
        # Scale the single-timepoint CI linearly by the selected point count.
        standard_error *= len(timepoints)
        rule = "Accumulated limit: single-point GUI Welch CI x timepoint count"
    else:
        rule = "GUI Welch single-point CI from global RMS SD"
    critical = t_critical_two_sided(alpha, df)
    return ConfidenceLimit(
        limit=critical * standard_error,
        df=df,
        standard_error=standard_error,
        critical_value=critical,
        rule=rule,
    )


def welch(values_a: list[float], values_b: list[float]) -> tuple[float, float, float]:
    if len(values_a) < 2 or len(values_b) < 2:
        return math.nan, math.nan, math.nan
    mean_a = mean(values_a)
    mean_b = mean(values_b)
    sd_a = sample_sd(values_a)
    sd_b = sample_sd(values_b)
    se_a = sd_a**2 / len(values_a)
    se_b = sd_b**2 / len(values_b)
    standard_error = math.sqrt(se_a + se_b)
    if standard_error == 0:
        statistic = math.inf if mean_a != mean_b else 0.0
        return statistic, math.inf, 0.0 if mean_a != mean_b else 1.0
    denominator = 0.0
    if len(values_a) > 1:
        denominator += se_a**2 / (len(values_a) - 1)
    if len(values_b) > 1:
        denominator += se_b**2 / (len(values_b) - 1)
    df = math.inf if denominator == 0 else (se_a + se_b) ** 2 / denominator
    statistic = (mean_b - mean_a) / standard_error
    return statistic, df, t_two_sided_p(statistic, df)


def accumulated_values(
    pool: PeptidePool,
    state: str,
    peptide: Peptide,
    timepoints: list[float],
    normalization: str,
) -> list[float]:
    per_timepoint = [
        finite_values(pool.measurements(state, peptide, timepoint, normalization))
        for timepoint in timepoints
    ]
    if not per_timepoint or any(not values for values in per_timepoint):
        return []
    replicate_count = min(len(values) for values in per_timepoint)
    return [
        sum(values[index] for values in per_timepoint)
        for index in range(replicate_count)
    ]


def build_records(
    pool: PeptidePool,
    control_state: str,
    compare_state: str,
    normalization: str,
    timepoints: list[float],
    alpha: float,
    accumulated: bool,
    confidence_limit: ConfidenceLimit,
) -> list[WoodsRecord]:
    records = []
    plot_name = "Accumulated" if accumulated else f"{timepoints[0]:g} sec"
    for peptide in pool.peptides:
        if accumulated:
            control_values = accumulated_values(pool, control_state, peptide, timepoints, normalization)
            compare_values = accumulated_values(pool, compare_state, peptide, timepoints, normalization)
        else:
            control_values = finite_values(pool.measurements(control_state, peptide, timepoints[0], normalization))
            compare_values = finite_values(pool.measurements(compare_state, peptide, timepoints[0], normalization))
        if not control_values or not compare_values:
            continue
        control_mean = mean(control_values)
        compare_mean = mean(compare_values)
        control_sd = sample_sd(control_values)
        compare_sd = sample_sd(compare_values)
        statistic, df, p_value = welch(control_values, compare_values)
        delta = compare_mean - control_mean
        significant = abs(delta) > confidence_limit.limit
        records.append(
            WoodsRecord(
                control_state,
                compare_state,
                peptide.protein,
                peptide.start,
                peptide.end,
                peptide.sequence,
                plot_name,
                tuple(timepoints),
                control_mean,
                control_sd,
                len(control_values),
                compare_mean,
                compare_sd,
                len(compare_values),
                delta,
                math.sqrt(control_sd**2 + compare_sd**2),
                statistic,
                df,
                p_value,
                confidence_limit.limit,
                significant,
            )
        )
    return records


def plot_records(
    records: list[WoodsRecord],
    output_base: Path,
    title: str,
    ylabel: str,
    alpha: float,
    formats: list[str],
    dpi: int,
    width: float,
    height: float,
    highlight_significant: bool,
    show_errorbars: bool,
    confidence_limit: ConfidenceLimit,
    y_min: float | None,
    y_max: float | None,
    x_min: float | None,
    x_max: float | None,
    show_title: bool,
    show_axis_labels: bool,
    show_ci_label: bool,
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
    if x_min is None:
        x_min = 0.0
    if x_max is None:
        x_max = max(record.end for record in records)
    if x_min >= x_max:
        raise ValueError("x_min must be smaller than x_max.")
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
    if highlight_significant and confidence_limit.limit > 0:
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
        color = "#cf4b3e" if record.delta >= 0 else "#3478b8"
        if not record.significant:
            color = "#999999"
        ax.plot(
            [record.start, record.end],
            [record.delta, record.delta],
            color=color,
            linewidth=2.2 if record.significant else 1.4,
            alpha=0.9,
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
    ax.set_xlim(x_min, x_max)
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
            f"GUI Welch {100 * (1 - alpha):.0f}% CI: +/- {confidence_limit.limit:.4g}",
            transform=ax.transAxes,
            ha="right",
            va="top",
            fontsize=9,
            color="#555555",
        )
    written = []
    for fmt in formats:
        out = output_base.with_suffix(f".{fmt}")
        fig.savefig(out, dpi=dpi)
        written.append(out)
    plt.close(fig)
    return written


def safe_name(value: str) -> str:
    result = "".join(char if char.isalnum() or char in "-_." else "_" for char in value)
    return result.strip("_") or "woods"


def residue_intervals(residues: list[int]) -> list[tuple[int, int]]:
    if not residues:
        return []
    sorted_residues = sorted(set(residues))
    intervals = []
    start = previous = sorted_residues[0]
    for residue in sorted_residues[1:]:
        if residue == previous + 1:
            previous = residue
            continue
        intervals.append((start, previous))
        start = previous = residue
    intervals.append((start, previous))
    return intervals


def format_intervals(intervals: list[tuple[int, int]]) -> str:
    return ";".join(
        str(start) if start == end else f"{start}-{end}"
        for start, end in intervals
    )


def write_significant_residue_summary_csv(path: Path, records: list[WoodsRecord]) -> int:
    groups: dict[tuple[str, str, str, str, tuple[float, ...]], list[WoodsRecord]] = defaultdict(list)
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

    rows = []
    for (control_state, compare_state, protein, plot_name, timepoints), group in sorted(groups.items()):
        hits = [record for record in group if record.significant]
        residues = sorted(
            {
                residue
                for record in hits
                for residue in range(record.start, record.end + 1)
            }
        )
        intervals = residue_intervals(residues)
        positive_hits = [record for record in hits if record.delta > 0]
        negative_hits = [record for record in hits if record.delta < 0]
        rows.append(
            [
                control_state,
                compare_state,
                protein,
                plot_name,
                ";".join(f"{timepoint:g}" for timepoint in timepoints),
                len(hits),
                len(residues),
                format_intervals(intervals),
                len(positive_hits),
                len(negative_hits),
                (
                    ""
                    if not hits
                    else f"{min(record.delta for record in hits):.8g}"
                ),
                (
                    ""
                    if not hits
                    else f"{max(record.delta for record in hits):.8g}"
                ),
            ]
        )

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
                "Minimum significant delta",
                "Maximum significant delta",
            ]
        )
        writer.writerows(rows)
    return len(rows)


def write_records_csv(path: Path, records: list[WoodsRecord]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "Control State", "Compare State",
                "Protein", "Start", "End", "Sequence", "Plot", "Timepoints (sec)",
                "Control mean", "Control SD", "Control N", "Compare mean",
                "Compare SD", "Compare N", "Delta (Compare-Control)",
                "Propagated SD", "Welch t", "Welch df", "Welch p value",
                "GUI Welch CI limit", "Significant by GUI CI",
            ]
        )
        for record in records:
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
                    f"{record.control_mean:.8g}",
                    f"{record.control_sd:.8g}",
                    record.control_n,
                    f"{record.compare_mean:.8g}",
                    f"{record.compare_sd:.8g}",
                    record.compare_n,
                    f"{record.delta:.8g}",
                    f"{record.propagated_sd:.8g}",
                    "" if not math.isfinite(record.welch_t) else f"{record.welch_t:.8g}",
                    "" if not math.isfinite(record.welch_df) else f"{record.welch_df:.8g}",
                    "" if not math.isfinite(record.p_value) else f"{record.p_value:.8g}",
                    f"{record.confidence_limit:.8g}",
                    record.significant,
                ]
            )


def make_woods_plots(
    csv_path: Path,
    control_state: str,
    compare_states: list[str],
    value: str = "raw",
    plot_timepoints: list[str] | None = None,
    include_accumulated: bool = False,
    accumulated_timepoints: list[str] | None = None,
    output_dir: Path = Path("woods_output"),
    alpha: float = 0.01,
    formats: list[str] | None = None,
    dpi: int = 300,
    width: float = 8.0,
    height: float = 5.0,
    highlight_significant: bool = True,
    show_errorbars: bool = False,
    y_min: float | None = None,
    y_max: float | None = None,
    x_min: float | None = 0.0,
    x_max: float | None = None,
    show_title: bool = False,
    show_axis_labels: bool = False,
    show_ci_label: bool = False,
) -> list[Path]:
    normalization = normalize_mode(value)
    formats = formats or ["png", "pdf"]
    output_dir.mkdir(parents=True, exist_ok=True)
    pool = PeptidePool(csv_path)
    missing = [state for state in [control_state, *compare_states] if state not in pool.states]
    if missing:
        raise ValueError(
            "State was not found in CSV: "
            + ", ".join(missing)
            + ". Available: "
            + ", ".join(pool.states)
        )

    selected_timepoints = resolve_timepoints(pool, plot_timepoints or ["all"])
    accumulated_points = resolve_timepoints(
        pool, accumulated_timepoints or [f"{item:g}" for item in selected_timepoints]
    )
    written: list[Path] = []
    all_records: list[WoodsRecord] = []
    for compare_state in compare_states:
        ylabel = f"{compare_state} - {control_state} ({value_label(normalization)})"
        for timepoint in selected_timepoints:
            confidence_limit = gui_welch_confidence_limit(
                pool,
                control_state,
                compare_state,
                normalization,
                [timepoint],
                alpha,
                accumulated=False,
            )
            records = build_records(
                pool,
                control_state,
                compare_state,
                normalization,
                [timepoint],
                alpha,
                accumulated=False,
                confidence_limit=confidence_limit,
            )
            base = output_dir / safe_name(
                f"woods_{compare_state}_vs_{control_state}_{timepoint:g}s_{normalization}"
            )
            title = f"WOODs plot | {compare_state} - {control_state} | {timepoint:g} sec"
            written.extend(
                plot_records(
                    records,
                    base,
                    title,
                    ylabel,
                    alpha,
                    formats,
                    dpi,
                    width,
                    height,
                    highlight_significant,
                    show_errorbars,
                    confidence_limit,
                    y_min,
                    y_max,
                    x_min,
                    x_max,
                    show_title,
                    show_axis_labels,
                    show_ci_label,
                )
            )
            all_records.extend(records)

        if include_accumulated:
            confidence_limit = gui_welch_confidence_limit(
                pool,
                control_state,
                compare_state,
                normalization,
                accumulated_points,
                alpha,
                accumulated=True,
            )
            records = build_records(
                pool,
                control_state,
                compare_state,
                normalization,
                accumulated_points,
                alpha,
                accumulated=True,
                confidence_limit=confidence_limit,
            )
            label = "_".join(f"{item:g}s" for item in accumulated_points)
            base = output_dir / safe_name(
                f"woods_{compare_state}_vs_{control_state}_accumulated_{label}_{normalization}"
            )
            title = f"WOODs plot | Accumulated | {compare_state} - {control_state}"
            accumulated_ylabel = f"Σ({compare_state} - {control_state}) ({value_label(normalization)})"
            written.extend(
                plot_records(
                    records,
                    base,
                    title,
                    accumulated_ylabel,
                    alpha,
                    formats,
                    dpi,
                    width,
                    height,
                    highlight_significant,
                    show_errorbars,
                    confidence_limit,
                    y_min,
                    y_max,
                    x_min,
                    x_max,
                    show_title,
                    show_axis_labels,
                    show_ci_label,
                )
            )
            all_records.extend(records)

    stats_path = output_dir / safe_name(f"woods_welch_statistics_{normalization}.csv")
    write_records_csv(stats_path, all_records)
    written.append(stats_path)
    summary_path = output_dir / safe_name(
        f"woods_significant_residue_ranges_{normalization}.csv"
    )
    write_significant_residue_summary_csv(summary_path, all_records)
    written.append(summary_path)
    return written


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", required=True, type=Path, help="PeptidePOOL CSV path.")
    parser.add_argument("--control-state", required=True, help="Control State name.")
    parser.add_argument("--compare-state", required=True, nargs="+", help="State name(s) to compare.")
    parser.add_argument("--value", default="raw", help="Y-axis value: #D/raw, theoretical, or full-d.")
    parser.add_argument("--timepoints", nargs="+", default=["all"], help="Timepoint(s), e.g. 180 or 180s. Use all for every timepoint.")
    parser.add_argument("--include-accumulated", action="store_true", help="Also make an accumulated WOODs plot.")
    parser.add_argument("--accumulated-timepoints", nargs="+", default=None, help="Timepoints used for accumulated Welch. Default: selected --timepoints.")
    parser.add_argument("--output-dir", type=Path, default=Path("woods_output"))
    parser.add_argument("--alpha", type=float, default=0.01, help="Welch alpha.")
    parser.add_argument("--formats", nargs="+", default=["png", "pdf"], choices=["png", "pdf"])
    parser.add_argument("--dpi", type=int, default=300)
    parser.add_argument("--width", type=float, default=8.0)
    parser.add_argument("--height", type=float, default=5.0)
    parser.add_argument("--no-ci-band", action="store_true", help="Do not draw the gray GUI Welch CI band.")
    parser.add_argument("--show-errorbars", action="store_true", help="Draw propagated SD error bars.")
    parser.add_argument("--y-min", type=float, default=None, help="Manual Y-axis minimum.")
    parser.add_argument("--y-max", type=float, default=None, help="Manual Y-axis maximum.")
    parser.add_argument("--x-min", type=float, default=0.0, help="Manual X-axis minimum. Default: 0.")
    parser.add_argument("--x-max", type=float, default=None, help="Manual X-axis maximum. Default: max peptide end residue.")
    parser.add_argument("--show-title", action="store_true", help="Show graph title.")
    parser.add_argument("--show-axis-labels", action="store_true", help="Show X/Y axis labels.")
    parser.add_argument("--show-ci-label", action="store_true", help="Show GUI Welch CI text label.")
    return parser


def main() -> None:
    args = build_parser().parse_args()
    written = make_woods_plots(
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
        highlight_significant=not args.no_ci_band,
        show_errorbars=args.show_errorbars,
        y_min=args.y_min,
        y_max=args.y_max,
        x_min=args.x_min,
        x_max=args.x_max,
        show_title=args.show_title,
        show_axis_labels=args.show_axis_labels,
        show_ci_label=args.show_ci_label,
    )
    print("Wrote:")
    for path in written:
        print(path)


if __name__ == "__main__":
    main()
