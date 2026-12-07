#!/usr/bin/env python3
"""Standalone HDX uptake overlays using Jhsmit/HDXrate (EX2 model).

No existing uptake scripts are imported or modified. HDXrate calculates k_int
from sequence/temperature/pH; PF changes k_obs, not k_int. See the companion
Notebook and pf_uptake_overlay_README.md for conventions and examples.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.metadata
import json
import math
import re
import sys
import textwrap
from collections import defaultdict
from dataclasses import asdict, dataclass
from pathlib import Path
from statistics import mean, stdev

ROOT = Path(__file__).resolve().parent
# Optional local dependencies leave the existing Python environment untouched.
for folder in (ROOT / ".python_deps", ROOT / ".pf_uptake_deps"):
    if folder.is_dir():
        sys.path.insert(0, str(folder))

import numpy as np


@dataclass(frozen=True)
class Config:
    ph: float
    temperature_c: float
    d_fraction: float
    pf_values: tuple[float, ...] = (1, 10, 100, 1000)
    ph_is_pd: bool = False
    reference: str = "poly"
    exclude_nterm: int = 2
    rate_context: str = "internal"
    mode: str = "corrected-d"
    back_exchange: str = "full-d"
    full_d_d_fraction: float = 1.0
    grouping: str = "sample"
    missing_full_d: str = "error"

    def validate(self):
        if not math.isfinite(self.ph) or not 0 <= self.ph <= 14:
            raise ValueError("pH/pD must be finite and between 0 and 14.")
        if not math.isfinite(self.temperature_c) or self.temperature_c <= -273.15:
            raise ValueError("Temperature must be finite and above absolute zero.")
        if not 0 < self.d_fraction <= 1 or not 0 < self.full_d_d_fraction <= 1:
            raise ValueError("D fractions must be > 0 and <= 1.")
        if not self.pf_values or any(not math.isfinite(p) or p < 1 for p in self.pf_values):
            raise ValueError("Specify at least one finite PF >= 1 (EX2 protection model).")
        if len(set(self.pf_values)) != len(self.pf_values):
            raise ValueError("Duplicate PF values are not allowed.")
        if self.exclude_nterm < 1 or not isinstance(self.exclude_nterm, int):
            raise ValueError("exclude_nterm must be an integer >= 1.")
        choices = {"reference": ("poly", "oligo", "3ala"),
                   "rate_context": ("internal", "peptide"),
                   "mode": ("raw", "corrected-d", "full-d", "max-d", "observed-max"),
                   "back_exchange": ("full-d", "none"),
                   "grouping": ("sample", "region"),
                   "missing_full_d": ("error", "skip")}
        for field, values in choices.items():
            if getattr(self, field) not in values:
                raise ValueError(f"Invalid {field}: {getattr(self, field)}")


@dataclass
class PeptideRow:
    source: str
    state: str
    protein: str
    start: int
    end: int
    sequence: str
    charge: str
    max_d: float | None
    full_d: float | None
    measurements: dict[float, list[float]]


def clean_sequence(sequence: str) -> str:
    sequence = re.sub(r"[\s*]", "", sequence).upper()
    if not sequence or any(aa not in "ACDEFGHIKLMNPQRSTVWY" for aa in sequence):
        raise ValueError(f"Use the actual 20-amino-acid sequence, not consensus X: {sequence!r}")
    return sequence


def number(value: str) -> float | None:
    try:
        parsed = float(value)
        return parsed if math.isfinite(parsed) else None
    except (ValueError, TypeError):
        return None


def time_seconds(label: str) -> float | None:
    match = re.fullmatch(r"(\d+(?:\.\d+)?)\s*(s|sec|m|min|h|d)?", label.strip(), re.I)
    if not match:
        return None
    return float(match[1]) * {"s": 1, "sec": 1, "m": 60, "min": 60, "h": 3600, "d": 86400}[match[2].lower() if match[2] else "s"]


def read_csv(path: Path, sequence=None, start=None, end=None) -> list[PeptideRow]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.reader(handle))
    base = ["State", "Protein", "Start", "End", "Sequence", "Search RT", "Charge", "Max D"]
    header_index = next((i for i, row in enumerate(rows) if [s.strip() for s in row[:8]] == base), None)
    if header_index is None:
        raise ValueError(f"No HDExaminer field header: {path}")
    header = rows[header_index]
    times = next((r for r in reversed(rows[:header_index])
                  if any(time_seconds(v) is not None or v.strip().lower() == "full-d" for v in r[8:])), None)
    if times is None:
        raise ValueError(f"No exposure-time header: {path}")
    full_cols, data_cols = [], []
    group = ""
    for col, field in enumerate(header):
        if col < len(times) and times[col].strip():
            group = times[col].strip()
        if col < 8 or field.strip() != "#D":
            continue
        if group.lower() == "full-d":
            full_cols.append(col)
        elif time_seconds(group) is not None:
            data_cols.append((time_seconds(group), col))
    if not data_cols:
        raise ValueError(f"No #D time columns: {path}")
    result = []
    for row in rows[header_index + 1:]:
        if len(row) < 8 or not row[0].strip() or not row[4].strip():
            continue
        # Blank/no-usable rows carry no measurements and are not rate inputs.
        measurements = defaultdict(list)
        for t, col in data_cols:
            value = number(row[col]) if col < len(row) else None
            if value is not None:
                measurements[t].append(value)
        if not measurements:
            continue
        seq = clean_sequence(row[4])
        begin, stop = int(float(row[2])), int(float(row[3]))
        if (sequence is not None and seq != clean_sequence(sequence)) or (start is not None and begin != start) or (end is not None and stop != end):
            continue
        if stop - begin + 1 != len(seq):
            raise ValueError(f"Sequence length disagrees with Start/End in {path.name}: {begin}-{stop}")
        full = [v for col in full_cols if col < len(row) for v in [number(row[col])] if v is not None]
        result.append(PeptideRow(str(path.resolve()), row[0].strip(), row[1].strip(), begin, stop,
                                 seq, row[6].strip(), number(row[7]), mean(full) if full else None,
                                 dict(measurements)))
    return result


def intrinsic_rates(sequence: str, config: Config) -> tuple[np.ndarray, np.ndarray]:
    """Return k_int (s^-1) and the amides retained in the observed peptide.

    Internal context pads with alanines to disable free-peptide N/C-terminal
    corrections during intact-protein labelling. Padding does not change
    internal rates: HDXrate uses the previous and current amino-acid side chains.
    The first peptide amides are excluded later to model post-digest loss.
    """
    from hdxrate import k_int_from_sequence
    sequence = clean_sequence(sequence)
    config.validate()
    seq_input = "A" + sequence + "A" if config.rate_context == "internal" else sequence
    if len(seq_input) < 3:
        raise ValueError("HDXrate free-peptide calculations require at least 3 residues.")
    rates = np.asarray(k_int_from_sequence(
        seq_input, config.temperature_c + 273.15, config.ph,
        reference=config.reference, exchange_type="HD",
        d_percentage=config.d_fraction * 100, ph_correction=not config.ph_is_pd,
    ), dtype=float)
    if config.rate_context == "internal":
        rates = rates[1:-1]
    mask = np.array([i >= config.exclude_nterm and aa != "P" for i, aa in enumerate(sequence)])
    if not mask.any():
        raise ValueError(f"No observable amides after N-terminal/Pro exclusions: {sequence}")
    if not np.all(np.isfinite(rates[mask])) or np.any(rates[mask] < 0):
        raise ValueError("HDXrate returned invalid rates for observable amides.")
    return rates, mask


def theoretical_uptake(times, rates, mask, pf: float, d_fraction: float) -> np.ndarray:
    """Ideal #D = f_D sum(1-exp(-k_int*t/PF)); stable at short times."""
    times = np.asarray(times, dtype=float)
    if np.any(~np.isfinite(times)) or np.any(times < 0) or not math.isfinite(pf) or pf < 1:
        raise ValueError("Times must be finite/nonnegative and PF >= 1.")
    return d_fraction * (-np.expm1(-times[:, None] * rates[mask][None, :] / pf)).sum(axis=1)


def series_key(row: PeptideRow) -> tuple:
    return row.source, row.protein, row.start, row.end, row.sequence, row.state


def observed_maxima(rows: list[PeptideRow]) -> dict[tuple, float]:
    """Peak timepoint mean per source/protein/peptide/state, pooling charges."""
    buckets = defaultdict(lambda: defaultdict(list))
    for row in rows:
        for t, values in row.measurements.items():
            buckets[series_key(row)][t].extend(values)
    result = {}
    for key, by_time in buckets.items():
        values = [mean(v) for v in by_time.values() if v]
        peak = max(values) if values else 0.0
        if not math.isfinite(peak) or peak <= 0:
            raise ValueError(f"No positive measured timepoint mean for observed-max: {key}")
        result[key] = peak
    return result


def uses_full_d(config: Config) -> bool:
    return config.mode in ("corrected-d", "full-d") or (
        config.mode in ("raw", "max-d") and config.back_exchange == "full-d")


def scale_factors(row: PeptideRow, n_amides: int, config: Config,
                  observed_max: float | None = None) -> tuple[float, float]:
    """Multipliers for experimental raw #D and ideal theoretical #D.

    Each row uses only its own Full-D (same source/state/peptide/charge).
    A uniform peptide-level retention approximation is used for raw overlays.
    """
    if config.mode == "observed-max":
        if observed_max is None or not math.isfinite(observed_max) or observed_max <= 0:
            raise ValueError("observed-max requires a positive measured peak mean.")
        return 100.0 / observed_max, 100.0 / (n_amides * config.d_fraction)
    full_ideal = n_amides * config.full_d_d_fraction
    if uses_full_d(config) and (row.full_d is None or row.full_d <= 0):
        raise ValueError(f"Missing/invalid Full-D: {Path(row.source).name}, {row.state}, {row.start}-{row.end}, charge {row.charge}")
    if config.mode == "corrected-d":
        return full_ideal / row.full_d, 1.0
    if config.mode == "full-d":
        return 100.0 / row.full_d, 100.0 / full_ideal
    retention = row.full_d / full_ideal if config.back_exchange == "full-d" else 1.0
    if config.mode == "raw":
        return 1.0, retention
    if row.max_d is None or row.max_d <= 0:
        raise ValueError(f"Missing/invalid Max D: {row.source}, {row.start}-{row.end}")
    return 100.0 / row.max_d, retention * 100.0 / row.max_d


def source_label(source: str) -> str:
    return Path(source).stem


def reg_label(source: str) -> str:
    match = re.search(r"_reg(\d+)$", Path(source).stem, re.I)
    return "reg" + match[1] if match else "unassigned_reg"


def short_sample_label(source: str) -> str:
    stem = source_label(source)
    if "AAV2WTFP" in stem:
        return "WT"
    match = re.search(r"AAV2([A-Z]\d+[A-Z])FP", stem)
    return match[1] if match else stem


def consensus(sequences: list[str]) -> str:
    if len({len(s) for s in sequences}) != 1:
        raise ValueError("Cannot align unequal-length peptides by residue number.")
    return "".join(chars[0] if len(set(chars)) == 1 else "X" for chars in zip(*sequences))


def write_table(path, fields, records):
    with Path(path).open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(records)


def render_png(path, title, experiments, theories, config, plot_times):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    # About 9 cm wide: three panels fit across a landscape A4 page.
    fig, ax = plt.subplots(figsize=(3.6, 2.7), layout="constrained")
    known = {"NaCl": "#222222", "CaCl2": "#e74c3c", "MgCl2": "#008b70"}
    combined = {("WT", "NaCl"): "#111827", ("WT", "CaCl2"): "#ef4444",
                ("D561A", "NaCl"): "#2563eb", ("D561A", "CaCl2"): "#f97316",
                ("E562A", "NaCl"): "#059669", ("E562A", "CaCl2"): "#84cc16",
                ("E563A", "NaCl"): "#d97706", ("E563A", "CaCl2"): "#ec4899",
                ("E564A", "NaCl"): "#7c3aed", ("E564A", "CaCl2"): "#06b6d4"}
    palette = list(combined.values())
    colors = {}
    for i, (label, state, points) in enumerate(experiments):
        color = (known.get(state, palette[i % len(palette)]) if config.grouping == "sample"
                 else combined.get((label.split(" | ")[0], state), palette[i % len(palette)]))
        colors[label] = color
        if points:
            ax.errorbar([p[0] for p in points], [p[1] for p in points], yerr=[p[2] for p in points],
                        color=color, marker="s" if state == "CaCl2" else "o", ms=3.2, lw=1.1,
                        elinewidth=.8, capsize=2, label=label)
    styles = ["--", ":", "-.", (0, (5, 2, 1, 2, 1, 2))]
    for label, pf, times, values, theory_label in theories:
        color = "#59616b" if theory_label == "Theory" else colors[label]
        ax.plot(times, values, color=color, lw=1.0,
                ls=styles[list(config.pf_values).index(pf) % len(styles)], alpha=.8,
                label=f"{theory_label} | PF={pf:g}")
    times_all = plot_times
    positive = [t for t in times_all if t > 0]
    if positive and max(positive) / min(positive) >= 20:
        if 0 in times_all:
            ax.set_xscale("symlog", linthresh=min(positive) / 10)
        else:
            ax.set_xscale("log")
    ax.set_xticks(sorted(set(times_all)))
    ax.set_xticklabels([f"{t:g}" for t in sorted(set(times_all))])
    ax.tick_params(axis="both", labelsize=8.5, pad=2)
    ax.set_xlabel("Labeling time (sec)", fontsize=9, labelpad=3)
    ax.set_ylabel({"raw": "#D (observed)", "corrected-d": "#D (Full-D corrected)",
                   "full-d": "Uptake (% Full-D)", "max-d": "Uptake (% Max D)",
                   "observed-max": "Uptake (%)"}[config.mode], fontsize=9, labelpad=3)
    lower, upper = ax.get_ylim()
    ax.set_ylim(min(0, lower), max(1, upper))
    print_title = "\n".join("\n".join(textwrap.wrap(line, 46)) for line in title.splitlines())
    fig.suptitle(print_title, fontsize=9, linespacing=1.05)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(color="#d9d9d9", linewidth=.4)
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", frameon=False,
               fontsize=8, ncols=2, handlelength=2, columnspacing=1.2,
               labelspacing=.25, borderpad=.15)
    fig.savefig(path, dpi=600, facecolor="white", bbox_inches=None)
    plt.close(fig)


def run_overlay(inputs, output_dir, config: Config, sequence=None, start=None, end=None,
                times=(0, 1, 10, 60, 180, 600, 3600)) -> list[Path]:
    config.validate()
    paths = [Path(p).resolve() for p in inputs]
    if len(set(paths)) != len(paths):
        raise ValueError("The same input file was supplied twice.")
    rows = [row for path in paths for row in read_csv(path, sequence, start, end)]
    if not paths:
        if config.mode == "observed-max":
            raise ValueError("observed-max requires measured CSV input; theory-only has no observed maximum.")
        if not sequence:
            raise ValueError("Supply CSV file(s), or --sequence for theory-only output.")
        seq = clean_sequence(sequence)
        points = {float(t): [] for t in times}
        if not points or any(not math.isfinite(t) or t < 0 for t in points):
            raise ValueError("Theory-only times must be finite and nonnegative.")
        # A synthetic ideal Full-D allows the same explicit scale conventions.
        _, mask = intrinsic_rates(seq, config)
        n = int(mask.sum())
        rows = [PeptideRow("theory_only", "Theory", "sequence", start or 1,
                           (start or 1) + len(seq) - 1, seq, "", float(n),
                           n * config.full_d_d_fraction, points)]
    if not rows:
        raise ValueError("No measured peptide rows match the requested filters.")
    skipped = []
    if uses_full_d(config) and config.missing_full_d == "skip":
        usable = []
        for row in rows:
            if row.full_d is None or row.full_d <= 0:
                skipped.append({"source": row.source, "state": row.state, "protein": row.protein,
                                "start": row.start, "end": row.end, "sequence": row.sequence,
                                "charge": row.charge, "reason": "missing/invalid own Full-D"})
            else:
                usable.append(row)
        rows = usable
        if not rows:
            raise ValueError("All selected rows lack a usable matching Full-D.")
        if skipped:
            print(f"Excluded {len(skipped)} row(s) without usable Full-D; see skipped_rows.csv.", file=sys.stderr)
    # Validate every baseline before writing any plots, avoiding partial runs
    # when an input lacks its matching Full-D control.
    rate_cache = {seq: intrinsic_rates(seq, config) for seq in {r.sequence for r in rows}}
    maxima = observed_maxima(rows) if config.mode == "observed-max" else {}
    for row in rows:
        scale_factors(row, int(rate_cache[row.sequence][1].sum()), config, maxima.get(series_key(row)))
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    grouped = defaultdict(list)
    for row in rows:
        key = ((row.source, row.protein, row.start, row.end, row.sequence) if config.grouping == "sample"
               else (reg_label(row.source), row.start, row.end))
        grouped[key].append(row)
    rate_records, empirical, theory_records, written = [], [], [], []
    recorded_sequences = set()
    for group_index, group_rows in enumerate(grouped.values(), 1):
        first = group_rows[0]
        groups = defaultdict(list)
        for row in group_rows:
            groups[(row.source, row.protein, row.sequence, row.state)].append(row)
        sequences = list({r.sequence for r in group_rows})
        seq_title = consensus(sequences)
        group_name = (source_label(first.source) if config.grouping == "sample" else reg_label(first.source))
        protein_id = hashlib.sha256(first.protein.encode()).hexdigest()[:8]
        slug = re.sub(r"[^A-Za-z0-9_.-]", "_", f"{group_name}_{protein_id}_{first.start}_{first.end}_{group_index}")
        observed_times = sorted({t for r in group_rows for t in r.measurements})
        positive = [t for t in observed_times if t > 0]
        dense = np.geomspace(min(positive), max(positive), 200) if positive else np.array([0.0])
        grid = np.unique(np.r_[dense, observed_times])
        experiments, theories, prism = [], [], {t: {} for t in grid}
        plotted_theories = defaultdict(list)
        for (source, protein, seq, state), series_rows in groups.items():
            label = state if config.grouping == "sample" else f"{short_sample_label(source)} | {state}"
            if config.grouping == "region" and len({r.protein for r in group_rows}) > 1:
                label += f" | {protein}"
            # Preserve distinct sources even if their shortened labels coincide.
            if any(previous_label == label for previous_label, _, _ in experiments):
                label += f" | series {len(experiments) + 1}"
            if seq not in recorded_sequences:
                recorded_sequences.add(seq)
                rates, mask = rate_cache[seq]
                for i, (aa, rate, used) in enumerate(zip(seq, rates, mask)):
                    rate_records.append({"sequence": seq, "peptide_position": i + 1, "amino_acid": aa,
                                         "k_int_per_s": float(rate) if np.isfinite(rate) else "inf",
                                         "included": bool(used)})
            rates, mask = rate_cache[seq]
            buckets, factors = defaultdict(list), []
            for row in series_rows:
                exp_factor, theory_factor = scale_factors(row, int(mask.sum()), config,
                                                        maxima.get(series_key(row)))
                factors.append(theory_factor)
                for t, values in row.measurements.items():
                    for raw in values:
                        value = raw * exp_factor
                        buckets[t].append(value)
                        empirical.append({"plot": slug, "source": row.source, "protein": row.protein,
                                          "state": state, "start": row.start, "end": row.end, "sequence": seq,
                                          "charge": row.charge, "time_s": t, "raw_d": raw,
                                          "full_d_mean": row.full_d, "value": value})
            points = [(t, mean(v), stdev(v) if len(v) > 1 else 0.0) for t, v in sorted(buckets.items())]
            experiments.append((label, state, points))
            for t, values in buckets.items():
                for replicate, value in enumerate(values, 1):
                    prism[t][f"{label} N{replicate}"] = value
            # Weight row-level retention by its number of observations, keeping
            # charges and Full-D baselines attached to their source measurements.
            weights = [sum(len(v) for v in r.measurements.values()) for r in series_rows]
            factor = float(np.average(factors, weights=weights)) if sum(weights) else mean(factors)
            for pf in config.pf_values:
                values = theoretical_uptake(grid, rates, mask, pf, config.d_fraction) * factor
                equivalent = any(np.allclose(values, prior, rtol=1e-12, atol=1e-12)
                                 for prior in plotted_theories[(seq, pf)])
                shared_scale = config.mode in ("observed-max", "corrected-d", "full-d") or (
                    config.mode == "raw" and config.back_exchange == "none")
                theory_label = ("Theory" if len(sequences) == 1 else f"{short_sample_label(source)} theory") if shared_scale else f"{label} theory"
                if not equivalent:
                    plotted_theories[(seq, pf)].append(values)
                    theories.append((label, pf, grid, values, theory_label))
                for t, value in zip(grid, values):
                    if not equivalent:
                        prism[float(t)][f"{theory_label} PF={pf:g}"] = float(value)
                    theory_records.append({"plot": slug, "source": source, "protein": protein,
                                           "state": state, "start": first.start, "end": first.end,
                                           "sequence": seq, "pf": pf, "time_s": float(t), "value": float(value)})
        title = f"{group_name} | {first.start}-{first.end}\n" + "\n".join(textwrap.wrap(seq_title, 72))
        png = output / f"{slug}.png"
        render_png(png, title, experiments, theories, config, observed_times)
        written.append(png)
        fields = ["Time (sec)"] + list(dict.fromkeys(k for t in grid for k in prism[float(t)]))
        write_table(output / f"{slug}_graphpad.csv", fields,
                    [{"Time (sec)": float(t), **prism[float(t)]} for t in grid])
    write_table(output / "intrinsic_rates.csv", ["sequence", "peptide_position", "amino_acid", "k_int_per_s", "included"], rate_records)
    write_table(output / "experimental_uptake.csv", ["plot", "source", "protein", "state", "start", "end", "sequence", "charge", "time_s", "raw_d", "full_d_mean", "value"], empirical)
    write_table(output / "theoretical_uptake.csv", ["plot", "source", "protein", "state", "start", "end", "sequence", "pf", "time_s", "value"], theory_records)
    write_table(output / "skipped_rows.csv", ["source", "state", "protein", "start", "end", "sequence", "charge", "reason"], skipped)
    write_table(output / "normalization_baselines.csv", ["source", "protein", "start", "end", "sequence", "state", "peak_timepoint_mean_d"],
                [dict(zip(["source", "protein", "start", "end", "sequence", "state"], key),
                      peak_timepoint_mean_d=value) for key, value in maxima.items()])
    metadata = {"config": asdict(config), "model": "EX2: k_obs=k_int/PF",
                "hdxrate_version": importlib.metadata.version("hdxrate"),
                "hdxrate_source": "https://github.com/Jhsmit/HDXrate",
                "inputs": [{"path": str(p), "sha256": hashlib.sha256(p.read_bytes()).hexdigest()} for p in paths],
                "effective_pD": config.ph if config.ph_is_pd else config.ph + 0.4 * config.d_fraction,
                "retention_model": "uniform peptide-level Full-D retention; not residue-specific",
                "replicate_policy": "all usable charge/time observations pooled; SD is descriptive",
                "skipped_rows": len(skipped),
                "observed_max_policy": "per source/protein/start/end/sequence/state maximum of raw timepoint means; pooled charges",
                "observed_max_theory_policy": "100 * D_ideal(t)/(N*f_D); independent of measured maximum and Full-D",
                "theory_display_policy": "identical curves with the same sequence and PF are drawn/exported to GraphPad once; long CSV retains state provenance",
                "rate_context": "alanine padded internal amides" if config.rate_context == "internal" else "free peptide termini"}
    (output / "run_settings.json").write_text(json.dumps(metadata, indent=2, ensure_ascii=False), encoding="utf-8")
    return written


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", nargs="*", type=Path)
    parser.add_argument("--output-dir", type=Path, default=Path("pf_uptake_output"))
    parser.add_argument("--sequence", help="Exact sequence filter, or sequence for theory-only calculation.")
    parser.add_argument("--start", type=int)
    parser.add_argument("--end", type=int)
    parser.add_argument("--ph", type=float, required=True, help="Labelling pH reading (or pD with --ph-is-pd).")
    parser.add_argument("--temperature-c", type=float, required=True)
    parser.add_argument("--d-fraction", type=float, required=True, help="Final labelling D2O fraction, e.g. 0.9.")
    parser.add_argument("--pf", type=float, nargs="+", default=[1, 10, 100, 1000])
    parser.add_argument("--ph-is-pd", action="store_true", help="Disable HDXrate pH-to-pD correction.")
    parser.add_argument("--reference", choices=["poly", "oligo", "3ala"], default="poly")
    parser.add_argument("--exclude-nterm", type=int, default=2, help="Number of peptide N-terminal residues excluded; default 2.")
    parser.add_argument("--rate-context", choices=["internal", "peptide"], default="internal")
    parser.add_argument("--mode", choices=["raw", "corrected-d", "full-d", "max-d", "observed-max"], default="corrected-d")
    parser.add_argument("--back-exchange", choices=["full-d", "none"], default="full-d", help="Theory retention in raw/max-d mode.")
    parser.add_argument("--full-d-d-fraction", type=float, default=1, help="D2O fraction used for Full-D controls.")
    parser.add_argument("--grouping", choices=["sample", "region"], default="sample")
    parser.add_argument("--missing-full-d", choices=["error", "skip"], default="error", help="Stop on missing Full-D, or exclude and report those rows.")
    parser.add_argument("--times", type=float, nargs="+", default=[0, 1, 10, 60, 180, 600, 3600], help="Seconds for theory-only calculation.")
    args = parser.parse_args()
    config = Config(args.ph, args.temperature_c, args.d_fraction, tuple(args.pf), args.ph_is_pd,
                    args.reference, args.exclude_nterm, args.rate_context, args.mode,
                    args.back_exchange, args.full_d_d_fraction, args.grouping, args.missing_full_d)
    try:
        outputs = run_overlay(args.inputs, args.output_dir, config, args.sequence, args.start, args.end, args.times)
    except (ValueError, ImportError) as exc:
        parser.exit(2, f"Error: {exc}\n")
    print(f"Created {len(outputs)} PNG plots and GraphPad CSVs in {args.output_dir.resolve()}")


if __name__ == "__main__":
    main()
