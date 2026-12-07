#!/usr/bin/env python3
"""Export peptide uptake values in a GraphPad Prism-friendly CSV format.

Input is an HDExaminer-style peptide-pool CSV with timepoint groups in the top
header and fields such as "#D", "%D", and optional "Full-D" columns in the
second header. Multiple input CSV files can be supplied at once.

Correction modes:
  raw          observed #D values.
  theoretical  #D normalized by Max D, then scaled to the theoretical
               exchangeable D count calculated from the supplied sequence.
  full-d       #D normalized by the matching row's measured Full-D #D at the
               end of the CSV. Full-D measured #D is treated as 100.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from statistics import mean


BASE_COLUMNS = ["State", "Protein", "Start", "End", "Sequence", "Search RT", "Charge", "Max D"]
VALID_MODES = ("raw", "theoretical", "full-d")


@dataclass(frozen=True)
class ValueColumn:
    time_s: float
    raw_col: int
    percent_col: int | None


@dataclass(frozen=True)
class Record:
    source_file: str
    state: str
    protein: str
    start: int
    end: int
    sequence: str
    charge: str
    time_s: float
    replicate: int
    uptake_d: float
    raw_d: float
    max_d: float
    theoretical_max_d: int
    full_d_mean: float | None
    full_d_values: tuple[float, ...]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Create GraphPad Prism-ready time vs D uptake CSV from peptide-pool CSV files."
    )
    parser.add_argument("csv_files", nargs="*", type=Path, help="Input peptide-pool CSV file(s).")
    parser.add_argument(
        "--input-dir",
        type=Path,
        default=None,
        help="Directory containing input peptide-pool CSV files. Used with --pattern.",
    )
    parser.add_argument(
        "--pattern",
        default="*.csv",
        help="Glob pattern used with --input-dir. Default: *.csv",
    )
    parser.add_argument(
        "--sequence",
        required=True,
        help="Exact peptide amino-acid sequence to export. '*' and spaces are ignored for matching.",
    )
    parser.add_argument(
        "--mode",
        choices=VALID_MODES,
        default="raw",
        help="D uptake value to export: raw, theoretical, or full-d. Default: raw.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=None,
        help="Exact output CSV path. If omitted, an automatic filename is created in --output-dir.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("."),
        help="Output directory used when --output is omitted. Default: current directory.",
    )
    parser.add_argument(
        "--wide",
        action="store_true",
        help="Also write a Prism XY-style wide table next to the long CSV.",
    )
    parser.add_argument(
        "--include-zero",
        action="store_true",
        help="Include time 0 rows if present. Default excludes time 0.",
    )
    return parser.parse_args()


def clean_sequence(sequence: str) -> str:
    return re.sub(r"[^A-Za-z]", "", sequence).upper()


def safe_filename_part(value: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", value).strip("_")
    return cleaned or "value"


def theoretical_exchangeable_d(sequence: str) -> int:
    """Approximate HDX theoretical max D: all residues except Pro, minus N terminus."""
    cleaned = clean_sequence(sequence)
    if not cleaned:
        raise ValueError("Sequence is empty after removing non-amino-acid characters.")
    return max(0, sum(1 for aa in cleaned if aa != "P") - 1)


def to_float(value: str) -> float | None:
    value = value.strip()
    if not value or value.upper() in {"N/A", "NA", "NAN"}:
        return None
    try:
        parsed = float(value)
    except ValueError:
        return None
    if math.isnan(parsed):
        return None
    return parsed


def time_to_seconds(label: str) -> float | None:
    label = label.strip()
    if not label or label.lower() == "full-d":
        return None
    match = re.fullmatch(r"(\d+(?:\.\d+)?)([smhd]?)", label, flags=re.IGNORECASE)
    if not match:
        return None
    value = float(match.group(1))
    unit = match.group(2).lower() or "s"
    return value * {"s": 1.0, "m": 60.0, "h": 3600.0, "d": 86400.0}[unit]


def read_rows(path: Path) -> list[list[str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.reader(handle))


def find_field_header_index(rows: list[list[str]]) -> int:
    for index, row in enumerate(rows):
        normalized = [cell.strip() for cell in row[: len(BASE_COLUMNS)]]
        if normalized == BASE_COLUMNS:
            return index
    raise ValueError("Could not find the peptide-pool field header row.")


def find_time_header(rows: list[list[str]], field_header_index: int) -> list[str]:
    candidates = rows[:field_header_index]
    for row in reversed(candidates):
        labels = [cell.strip() for cell in row[8:]]
        if any(time_to_seconds(label) is not None or label.lower() == "full-d" for label in labels):
            return row
    raise ValueError("Could not find the timepoint header row above the field header.")


def build_columns(time_header: list[str], field_header: list[str]) -> tuple[list[ValueColumn], list[int]]:
    current_group: str | None = None
    raw_by_time_and_block: list[tuple[float, int, int]] = []
    percent_by_block_col: dict[int, int] = {}
    full_d_cols: list[int] = []

    for col in range(max(len(time_header), len(field_header))):
        top = time_header[col].strip() if col < len(time_header) else ""
        field = field_header[col].strip() if col < len(field_header) else ""
        if top:
            current_group = top
        if col < len(BASE_COLUMNS) or current_group is None:
            continue

        if current_group.lower() == "full-d":
            if field == "#D":
                full_d_cols.append(col)
            continue

        time_s = time_to_seconds(current_group)
        if time_s is None:
            continue
        if field == "#D":
            raw_by_time_and_block.append((time_s, col, col))
        elif field == "%D":
            percent_by_block_col[col - 1] = col

    value_columns = [
        ValueColumn(time_s=time_s, raw_col=raw_col, percent_col=percent_by_block_col.get(block_col))
        for time_s, raw_col, block_col in raw_by_time_and_block
    ]
    value_columns.sort(key=lambda item: (item.time_s, item.raw_col))
    return value_columns, full_d_cols


def compute_value(
    raw_d: float,
    max_d: float,
    theoretical_max_d: int,
    mode: str,
    percent_d: float | None,
    full_d_mean: float | None,
) -> float | None:
    if mode == "raw":
        return raw_d
    if mode == "theoretical":
        if percent_d is not None:
            return percent_d / 100.0 * theoretical_max_d
        if max_d <= 0:
            return None
        return raw_d / max_d * theoretical_max_d
    if mode == "full-d":
        if full_d_mean is None or full_d_mean <= 0:
            return None
        return raw_d / full_d_mean * 100.0
    raise ValueError(f"Unknown mode: {mode}")


def load_records(path: Path, sequence: str, mode: str, include_zero: bool = False) -> list[Record]:
    rows = read_rows(path)
    field_header_index = find_field_header_index(rows)
    field_header = rows[field_header_index]
    time_header = find_time_header(rows, field_header_index)
    value_columns, full_d_cols = build_columns(time_header, field_header)
    if not value_columns:
        raise ValueError("No #D timepoint columns were found.")

    target_sequence = clean_sequence(sequence)
    theoretical_max_d = theoretical_exchangeable_d(sequence)
    records: list[Record] = []

    for row in rows[field_header_index + 1 :]:
        if len(row) < len(BASE_COLUMNS):
            continue
        row_sequence = row[4].strip()
        if clean_sequence(row_sequence) != target_sequence:
            continue

        max_d = to_float(row[7])
        if max_d is None:
            continue
        full_d_values = [
            value
            for col in full_d_cols
            if col < len(row)
            for value in [to_float(row[col])]
            if value is not None
        ]
        full_d_mean = mean(full_d_values) if full_d_values else None

        replicate_by_time: dict[float, int] = defaultdict(int)
        for value_column in value_columns:
            if not include_zero and value_column.time_s == 0:
                continue
            if value_column.raw_col >= len(row):
                continue
            raw_d = to_float(row[value_column.raw_col])
            if raw_d is None:
                continue
            percent_d = (
                to_float(row[value_column.percent_col])
                if value_column.percent_col is not None and value_column.percent_col < len(row)
                else None
            )
            uptake_d = compute_value(raw_d, max_d, theoretical_max_d, mode, percent_d, full_d_mean)
            if uptake_d is None:
                continue
            replicate_by_time[value_column.time_s] += 1
            records.append(
                Record(
                    source_file=path.name,
                    state=row[0].strip(),
                    protein=row[1].strip(),
                    start=int(float(row[2])),
                    end=int(float(row[3])),
                    sequence=row_sequence,
                    charge=row[6].strip(),
                    time_s=value_column.time_s,
                    replicate=replicate_by_time[value_column.time_s],
                    uptake_d=uptake_d,
                    raw_d=raw_d,
                    max_d=max_d,
                    theoretical_max_d=theoretical_max_d,
                    full_d_mean=full_d_mean,
                    full_d_values=tuple(full_d_values),
                )
            )
    return records


def records_to_rows(records: list[Record]) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for record in sorted(
        records,
        key=lambda r: (r.source_file, r.state, r.start, r.end, r.charge, r.time_s, r.replicate),
    ):
        rows.append(
            {
                "Source File": record.source_file,
                "State": record.state,
                "Protein": record.protein,
                "Start": record.start,
                "End": record.end,
                "Sequence": record.sequence,
                "Charge": record.charge,
                "Time (sec)": record.time_s,
                "Replicate": record.replicate,
                "D uptake": record.uptake_d,
                "Raw #D": record.raw_d,
                "Max D": record.max_d,
                "Theoretical max D": record.theoretical_max_d,
                "Full-D mean #D": record.full_d_mean,
                "Full-D raw #D": ";".join(f"{value:.6g}" for value in record.full_d_values),
            }
        )
    return rows


def write_long_csv(path: Path, records: list[Record], mode: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["Correction mode", mode])
        writer.writerow([])
        writer.writerow(
            [
                "Source File",
                "State",
                "Protein",
                "Start",
                "End",
                "Sequence",
                "Charge",
                "Time (sec)",
                "Replicate",
                "Output value",
                "Raw #D",
                "Max D",
                "Theoretical max D",
                "Full-D mean #D",
                "Full-D raw #D",
            ]
        )
        for record in sorted(
            records,
            key=lambda r: (r.source_file, r.state, r.start, r.end, r.charge, r.time_s, r.replicate),
        ):
            writer.writerow(
                [
                    record.source_file,
                    record.state,
                    record.protein,
                    record.start,
                    record.end,
                    record.sequence,
                    record.charge,
                    f"{record.time_s:g}",
                    record.replicate,
                    f"{record.uptake_d:.6g}",
                    f"{record.raw_d:.6g}",
                    f"{record.max_d:.6g}",
                    record.theoretical_max_d,
                    "" if record.full_d_mean is None else f"{record.full_d_mean:.6g}",
                    ";".join(f"{value:.6g}" for value in record.full_d_values),
                ]
            )


def state_sort_key(state: str) -> tuple[int, str]:
    preferred = ["NaCl", "CaCl2", "MgCl2"]
    if state in preferred:
        return preferred.index(state), state
    return len(preferred), state


def write_wide_csv(path: Path, records: list[Record]) -> None:
    buckets: dict[str, dict[float, dict[int, float]]] = defaultdict(lambda: defaultdict(dict))
    all_times: set[float] = set()
    max_replicates: dict[str, int] = defaultdict(int)
    for record in records:
        label = record.state
        time_s = record.time_s
        all_times.add(time_s)
        buckets[label][time_s][record.replicate] = record.uptake_d
        max_replicates[label] = max(max_replicates[label], record.replicate)

    times = sorted(all_times)
    labels = sorted(buckets, key=state_sort_key)
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        header = ["Time (sec)"]
        for label in labels:
            header.extend(f"{label} Y{replicate}" for replicate in range(1, max_replicates[label] + 1))
        writer.writerow(header)
        for time_s in times:
            row: list[str] = [f"{time_s:g}"]
            for label in labels:
                values = buckets[label].get(time_s, {})
                row.extend(
                    f"{values[replicate]:.6g}" if replicate in values else ""
                    for replicate in range(1, max_replicates[label] + 1)
                )
            writer.writerow(row)


def build_prism_rows(records: list[Record]) -> list[list[str]]:
    buckets: dict[str, dict[float, dict[int, float]]] = defaultdict(lambda: defaultdict(dict))
    full_d_buckets: dict[str, dict[int, float]] = defaultdict(dict)
    all_times: set[float] = set()
    max_replicates: dict[str, int] = defaultdict(int)
    for record in records:
        label = record.state
        time_s = record.time_s
        all_times.add(time_s)
        buckets[label][time_s][record.replicate] = record.uptake_d
        max_replicates[label] = max(max_replicates[label], record.replicate)
        for replicate, value in enumerate(record.full_d_values, start=1):
            full_d_buckets[label][replicate] = value
            max_replicates[label] = max(max_replicates[label], replicate)

    labels = sorted(buckets, key=state_sort_key)
    rows: list[list[str]] = [["Time"]]
    for label in labels:
        rows[0].extend(f"{label} N{replicate}" for replicate in range(1, max_replicates[label] + 1))

    for time_s in sorted(all_times):
        row: list[str] = [f"{time_s:g}"]
        for label in labels:
            values = buckets[label].get(time_s, {})
            row.extend(
                f"{values[replicate]:.6g}" if replicate in values else ""
                for replicate in range(1, max_replicates[label] + 1)
            )
        rows.append(row)
    if any(full_d_buckets.values()):
        row = ["Full-D"]
        for label in labels:
            values = full_d_buckets.get(label, {})
            row.extend(
                f"{values[replicate]:.6g}" if replicate in values else ""
                for replicate in range(1, max_replicates[label] + 1)
            )
        rows.append(row)
    return rows


def write_prism_csv(path: Path, records: list[Record]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerows(build_prism_rows(records))


def auto_output_filename(records: list[Record], sequence: str, mode: str) -> str:
    source_stems = sorted({Path(record.source_file).stem for record in records})
    source_part = source_stems[0] if len(source_stems) == 1 else "multiple_csv"
    ranges = sorted({(record.start, record.end) for record in records})
    range_part = "_".join(f"{start}-{end}" for start, end in ranges)
    sequence_part = clean_sequence(sequence)
    return (
        f"{safe_filename_part(source_part)}_"
        f"{safe_filename_part(range_part)}_"
        f"{safe_filename_part(sequence_part)}_"
        f"{safe_filename_part(mode)}.csv"
    )


def resolve_output_path(output: Path | None, records: list[Record], sequence: str, mode: str) -> Path:
    if output is None:
        output = Path(".")
    output = output.expanduser()
    if output.suffix.lower() == ".csv":
        return output
    return output / auto_output_filename(records, sequence, mode)


def export_graphpad_uptake(
    csv_files: list[Path],
    sequence: str,
    mode: str = "raw",
    output: Path | None = None,
    wide: bool = False,
    include_zero: bool = False,
) -> tuple[list[Record], list[dict[str, object]]]:
    all_records: list[Record] = []
    errors: list[str] = []
    for csv_file in csv_files:
        try:
            all_records.extend(load_records(csv_file, sequence, mode, include_zero=include_zero))
        except ValueError as exc:
            errors.append(f"{csv_file}: {exc}")

    if not all_records:
        detail = "\n".join(errors)
        raise SystemExit(f"No uptake values were exported for sequence {sequence!r}.\n{detail}")

    output = resolve_output_path(output, all_records, sequence, mode)
    output_rows = records_to_rows(all_records)
    write_long_csv(output, all_records, mode)
    prism_path = output.with_name(f"{output.stem}_prism.csv")
    write_prism_csv(prism_path, all_records)
    if wide:
        wide_path = output.with_name(f"{output.stem}_wide{output.suffix}")
        write_wide_csv(wide_path, all_records)
    return all_records, output_rows


def collect_csv_files(csv_files: list[Path], input_dir: Path | None, pattern: str) -> list[Path]:
    collected = list(csv_files)
    if input_dir is not None:
        collected.extend(sorted(input_dir.glob(pattern)))
    seen: set[Path] = set()
    unique_files: list[Path] = []
    for csv_file in collected:
        resolved = csv_file.expanduser()
        if resolved not in seen:
            seen.add(resolved)
            unique_files.append(resolved)
    if not unique_files:
        raise SystemExit("No input CSV files were supplied. Use CSV paths or --input-dir.")
    return unique_files


def main() -> None:
    args = parse_args()
    csv_files = collect_csv_files(args.csv_files, args.input_dir, args.pattern)
    output = args.output if args.output is not None else args.output_dir
    records, output_rows = export_graphpad_uptake(
        csv_files=csv_files,
        sequence=args.sequence,
        mode=args.mode,
        output=output,
        wide=args.wide,
        include_zero=args.include_zero,
    )
    output_path = resolve_output_path(output, records, args.sequence, args.mode)
    print(f"Wrote {len(records)} replicate values to {output_path}")
    print(f"Wrote Prism CSV to {output_path.with_name(f'{output_path.stem}_prism.csv')}")
    if args.wide:
        print(f"Wrote Prism wide table to {output_path.with_name(f'{output_path.stem}_wide{output_path.suffix}')}")


if __name__ == "__main__":
    main()
