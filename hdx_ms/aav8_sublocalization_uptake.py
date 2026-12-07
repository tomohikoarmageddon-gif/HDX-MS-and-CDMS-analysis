#!/usr/bin/env python3
"""Sub-localize HDX uptake by subtracting nested peptide pairs.

For peptides with the same Start and End positions differing by X residues,
this script subtracts the shorter peptide from the longer peptide:

    localized #D = #D(long peptide) - #D(short peptide)

If Full-D correction is requested, the localized value is:

    localized % Full-D = (#D_long - #D_short) / (FullD_long - FullD_short) * 100

By default the script reports raw localized #D and divides by X to report a
per-residue uptake. For the default X=1 this is the same as the localized
segment value.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from statistics import mean, stdev

from hdx_uptake_plots import render_gui_like_png


DEFAULT_INPUT = Path(
    'data/AAV8_NaCl_CaCl2_MgCl2_RemoveNoUsable＿N3_finalver_Pool_BX_merged_BX_charge_aligned.csv'
)

STATE_COLORS = {
    "NaCl": "#222222",
    "CaCl2": "#e74c3c",
    "MgCl2": "#2ca02c",
}


@dataclass(frozen=True)
class PeptideSummary:
    state: str
    protein: str
    start: int
    end: int
    sequence: str
    max_d_mean: float
    full_d_mean: float | None
    values: dict[float, tuple[float, float, int]]


def time_to_seconds(label: str) -> float | None:
    label = label.strip()
    if not label or label.lower() == "full-d":
        return None
    match = re.fullmatch(r"(\d+(?:\.\d+)?)([smhd]?)", label, re.IGNORECASE)
    if not match:
        return None
    value = float(match.group(1))
    unit = match.group(2).lower() or "s"
    return value * {"s": 1, "m": 60, "h": 3600, "d": 86400}[unit]


def parse_value_columns(rows: list[list[str]], use_right: bool) -> tuple[list[tuple[float, int]], list[int]]:
    time_header, field_header = rows[0], rows[1]
    target_field = "#D right" if use_right else "#D"
    value_cols: list[tuple[float, int]] = []
    full_d_cols: list[int] = []
    block_time: str | None = None
    for col, top in enumerate(time_header):
        if top.strip():
            block_time = top.strip()
        if col < 8 or block_time is None:
            continue
        field = field_header[col].strip()
        if block_time.lower() == "full-d":
            if field == "#D":
                full_d_cols.append(col)
            continue
        time_s = time_to_seconds(block_time)
        if time_s is not None and field == target_field:
            value_cols.append((time_s, col))
    value_cols.sort(key=lambda item: item[0])
    return value_cols, full_d_cols


def read_peptide_summaries(path: Path, use_right: bool = False) -> dict[tuple, PeptideSummary]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.reader(handle))
    if len(rows) < 3:
        return {}

    value_cols, full_d_cols = parse_value_columns(rows, use_right)
    value_buckets: dict[tuple, dict[float, list[float]]] = defaultdict(lambda: defaultdict(list))
    max_d_buckets: dict[tuple, list[float]] = defaultdict(list)
    full_d_buckets: dict[tuple, list[float]] = defaultdict(list)

    for row in rows[2:]:
        if len(row) < 8:
            continue
        try:
            state = row[0].strip()
            protein = row[1].strip()
            start = int(float(row[2]))
            end = int(float(row[3]))
            sequence = row[4].strip()
            max_d = float(row[7])
        except ValueError:
            continue
        if not state or not protein or not sequence:
            continue

        key = (state, protein, start, end, sequence)
        max_d_buckets[key].append(max_d)

        full_d_values = []
        for col in full_d_cols:
            if col < len(row) and row[col].strip():
                try:
                    full_d_values.append(float(row[col]))
                except ValueError:
                    pass
        if full_d_values:
            full_d_buckets[key].append(mean(full_d_values))

        for time_s, col in value_cols:
            if col < len(row) and row[col].strip():
                try:
                    value_buckets[key][time_s].append(float(row[col]))
                except ValueError:
                    pass

    summaries: dict[tuple, PeptideSummary] = {}
    for key, by_time in value_buckets.items():
        values = {}
        for time_s, vals in by_time.items():
            sd = stdev(vals) if len(vals) > 1 else 0.0
            values[time_s] = (mean(vals), sd, len(vals))
        state, protein, start, end, sequence = key
        summaries[key] = PeptideSummary(
            state=state,
            protein=protein,
            start=start,
            end=end,
            sequence=sequence,
            max_d_mean=mean(max_d_buckets[key]),
            full_d_mean=mean(full_d_buckets[key]) if full_d_buckets[key] else None,
            values=values,
        )
    return summaries


def source_label(path: Path) -> str:
    name = path.stem
    match = re.search(r"(reg\d+)", name, re.IGNORECASE)
    if match:
        return match.group(1).lower()
    return re.sub(r"[^A-Za-z0-9]+", "_", name).strip("_")


def make_localized_series(
    summaries: dict[tuple, PeptideSummary],
    end_delta: int,
    normalization: str,
    per_residue: bool,
    source: str = "",
) -> list[dict]:
    by_state_protein_start: dict[tuple[str, str, int], list[PeptideSummary]] = defaultdict(list)
    for peptide in summaries.values():
        by_state_protein_start[(peptide.state, peptide.protein, peptide.start)].append(peptide)

    localized = []
    for (_state, _protein, _start), peptides in by_state_protein_start.items():
        by_end = {pep.end: pep for pep in peptides}
        for short in peptides:
            long = by_end.get(short.end + end_delta)
            if long is None:
                continue

            if normalization == "full-d":
                if long.full_d_mean is None or short.full_d_mean is None:
                    continue
                denominator = long.full_d_mean - short.full_d_mean
                if denominator <= 0:
                    continue
            elif normalization == "max-d":
                denominator = long.max_d_mean - short.max_d_mean
                if denominator <= 0:
                    continue
            elif normalization == "none":
                denominator = 1.0
            else:
                raise ValueError(f"Unknown normalization mode: {normalization}")

            scale = end_delta if per_residue else 1
            values = {}
            common_times = sorted(set(long.values) & set(short.values))
            for time_s in common_times:
                long_avg, long_sd, long_n = long.values[time_s]
                short_avg, short_sd, short_n = short.values[time_s]
                diff = long_avg - short_avg
                diff_sd = math.sqrt(long_sd ** 2 + short_sd ** 2)
                if normalization in {"full-d", "max-d"}:
                    diff = diff / denominator * 100.0
                    diff_sd = diff_sd / denominator * 100.0
                values[time_s] = (diff / scale, diff_sd / scale, min(long_n, short_n))

            if not values:
                continue

            loc_start = short.end + 1
            loc_end = long.end
            loc_sequence = long.sequence[-end_delta:] if len(long.sequence) >= end_delta else long.sequence
            localized.append(
                {
                    "state": long.state,
                    "source": source,
                    "protein": long.protein,
                    "start": long.start,
                    "short_end": short.end,
                    "long_end": long.end,
                    "localized_start": loc_start,
                    "localized_end": loc_end,
                    "localized_sequence": loc_sequence,
                    "short_sequence": short.sequence,
                    "long_sequence": long.sequence,
                    "values": values,
                }
            )
    localized.sort(key=lambda item: (item["source"], item["protein"], item["localized_start"], item["localized_end"], item["state"], item["start"]))
    return localized


def y_axis_label(normalization: str, per_residue: bool) -> str:
    suffix = " per residue" if per_residue else ""
    if normalization == "full-d":
        return f"Localized uptake (% Full-D){suffix}"
    if normalization == "max-d":
        return f"Localized uptake (% MaxD){suffix}"
    return f"Localized uptake (#D){suffix}"


def write_localized_csv(localized: list[dict], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow([
            "Source", "State", "Protein", "Start", "Short_End", "Long_End",
            "Localized_Start", "Localized_End", "Localized_Sequence",
            "Short_Sequence", "Long_Sequence", "Time_s", "Mean", "SD", "N",
        ])
        for item in localized:
            for time_s, (avg, sd, n) in sorted(item["values"].items()):
                writer.writerow([
                    item["source"], item["state"], item["protein"], item["start"], item["short_end"], item["long_end"],
                    item["localized_start"], item["localized_end"], item["localized_sequence"],
                    item["short_sequence"], item["long_sequence"], time_s, avg, sd, n,
                ])


def write_plots(localized: list[dict], output_dir: Path, normalization: str, per_residue: bool) -> list[Path]:
    written = []
    grouped: dict[tuple, list[dict]] = defaultdict(list)
    for item in localized:
        key = (
            item["source"], item["protein"], item["start"], item["short_end"], item["long_end"],
            item["localized_start"], item["localized_end"], item["localized_sequence"],
        )
        grouped[key].append(item)

    y_label = y_axis_label(normalization, per_residue)
    for key, items in sorted(grouped.items()):
        source, protein, start, short_end, long_end, loc_start, loc_end, loc_seq = key
        series = []
        for item in sorted(items, key=lambda x: x["state"]):
            marker = "square" if item["state"] == "CaCl2" else "circle"
            series.append({"name": item["state"], "values": item["values"], "marker": marker})
        title_prefix = f"{source} " if source else ""
        title = f"{title_prefix}{loc_start}-{loc_end} {loc_seq} ({start}-{long_end} minus {start}-{short_end})"
        file_prefix = f"{source}_" if source else ""
        out = output_dir / "plots" / f"{file_prefix}{protein}_{loc_start}_{loc_end}_from_{start}_{short_end}_{long_end}.png"
        render_gui_like_png(series, title, y_label, out, STATE_COLORS, symmetric_y=True)
        written.append(out)
    return written


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Draw sub-localized HDX uptake plots.")
    parser.add_argument("--input", type=Path, action="append",
                        help="Input CSV. Repeat this option for multiple files. Defaults to the AAV8 CSV.")
    parser.add_argument("--output-dir", type=Path, default=Path("aav8_sublocalization_output"))
    parser.add_argument("--end-delta", type=int, default=1,
                        help="Pair peptides whose End positions differ by this many residues.")
    parser.add_argument("--normalization", choices=["full-d", "max-d", "none"], default="none")
    parser.add_argument("--total-segment", action="store_true",
                        help="Do not divide by end-delta. Default reports per-residue uptake.")
    parser.add_argument("--use-right", action="store_true", help="Use '#D right' instead of '#D'.")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.end_delta < 1:
        raise SystemExit("--end-delta must be 1 or larger.")

    inputs = args.input or [DEFAULT_INPUT]
    all_localized = []
    summary_count = 0
    for input_path in inputs:
        summaries = read_peptide_summaries(input_path, use_right=args.use_right)
        summary_count += len(summaries)
        all_localized.extend(make_localized_series(
            summaries,
            end_delta=args.end_delta,
            normalization=args.normalization,
            per_residue=not args.total_segment,
            source=source_label(input_path),
        ))
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_localized_csv(all_localized, args.output_dir / "localized_uptake_summary.csv")
    written = write_plots(all_localized, args.output_dir, args.normalization, per_residue=not args.total_segment)

    print(f"Read {summary_count} peptide/state summaries from {len(inputs)} file(s).")
    print(f"End delta: {args.end_delta}")
    print(f"Normalization: {args.normalization}")
    print(f"Per residue: {not args.total_segment}")
    print(f"Wrote {len(all_localized)} localized state series.")
    print(f"Wrote {len(written)} PNG plots to {args.output_dir.resolve() / 'plots'}")
    print(f"Wrote summary table to {(args.output_dir / 'localized_uptake_summary.csv').resolve()}")


if __name__ == "__main__":
    main()
