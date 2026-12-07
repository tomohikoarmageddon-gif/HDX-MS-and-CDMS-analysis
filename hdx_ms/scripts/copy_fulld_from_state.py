from __future__ import annotations

import argparse
import csv
import shutil
from collections import Counter
from datetime import datetime
from pathlib import Path


SOURCE_STATE = "NaCl"
FULL_D_GROUP_NAME = "Full-D"
FULL_D_GROUP_WIDTH = 6
MATCH_COLUMNS = (1, 2, 3, 4, 6, 7)  # Protein, Start, End, Sequence, Charge, Max D


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Copy Full-D values from one State to matching peptide rows in other States. "
            "Rows are matched by Protein, Start, End, Sequence, Charge, and Max D."
        )
    )
    parser.add_argument("csv_path", type=Path, help="Input peptide-pool CSV.")
    parser.add_argument(
        "--source-state",
        default=SOURCE_STATE,
        help=f"State to copy Full-D values from. Default: {SOURCE_STATE}.",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        help=(
            "Output CSV path. If omitted, writes "
            "'<input>_FullD_copied_from_<source-state>.csv' next to the input CSV."
        ),
    )
    parser.add_argument(
        "--in-place",
        action="store_true",
        help="Overwrite the input CSV after creating a backup.",
    )
    parser.add_argument(
        "--backup-suffix",
        default=None,
        help=(
            "Backup suffix for --in-place. Default: "
            "'.bak_copy_FullD_YYYYMMDD_HHMMSS'."
        ),
    )
    return parser.parse_args()


def detect_line_terminator(path: Path) -> str:
    sample = path.read_bytes()[:65536]
    if b"\r\n" in sample:
        return "\r\n"
    if b"\r" in sample:
        return "\r"
    return "\n"


def find_fulld_columns(top_header: list[str]) -> list[int]:
    columns: list[int] = []
    for start_column, value in enumerate(top_header):
        if value == FULL_D_GROUP_NAME:
            columns.extend(range(start_column, start_column + FULL_D_GROUP_WIDTH))
    return columns


def has_any_value(row: list[str], columns: list[int]) -> bool:
    return any(column < len(row) and row[column] != "" for column in columns)


def row_key(row: list[str]) -> tuple[str, ...]:
    return tuple(row[column] if column < len(row) else "" for column in MATCH_COLUMNS)


def default_output_path(input_path: Path, source_state: str) -> Path:
    safe_state = "".join(char if char.isalnum() or char in "-_" else "_" for char in source_state)
    return input_path.with_name(
        f"{input_path.stem}_FullD_copied_from_{safe_state}{input_path.suffix}"
    )


def load_csv(path: Path) -> list[list[str]]:
    with path.open(newline="") as handle:
        return list(csv.reader(handle))


def write_csv(path: Path, rows: list[list[str]], line_terminator: str) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, lineterminator=line_terminator)
        writer.writerows(rows)


def make_backup(input_path: Path, suffix: str | None) -> Path:
    if suffix is None:
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        suffix = f".bak_copy_FullD_{timestamp}"
    backup_path = input_path.with_name(f"{input_path.name}{suffix}")
    shutil.copy2(input_path, backup_path)
    return backup_path


def copy_fulld_from_state(
    rows: list[list[str]], source_state: str
) -> tuple[dict[str, int], Counter[str]]:
    if len(rows) < 2:
        raise ValueError("CSV must contain two header rows.")

    fulld_columns = find_fulld_columns(rows[0])
    if not fulld_columns:
        raise ValueError("Could not find any Full-D column groups in the first header row.")

    source_values: dict[tuple[str, ...], list[str]] = {}
    duplicate_sources = 0
    for row in rows[2:]:
        if row[0] != source_state or not has_any_value(row, fulld_columns):
            continue
        key = row_key(row)
        values = [row[column] if column < len(row) else "" for column in fulld_columns]
        if key in source_values and source_values[key] != values:
            duplicate_sources += 1
        source_values[key] = values

    rows_changed = 0
    cells_copied = 0
    missing_source_rows = 0
    rows_changed_by_state: Counter[str] = Counter()

    for row in rows[2:]:
        if row[0] == source_state:
            continue

        source = source_values.get(row_key(row))
        if source is None:
            missing_source_rows += 1
            continue

        changed = False
        for column, value in zip(fulld_columns, source):
            if column >= len(row):
                row.extend([""] * (column + 1 - len(row)))
            if row[column] == value:
                continue
            if value:
                cells_copied += 1
            row[column] = value
            changed = True

        if changed:
            rows_changed += 1
            rows_changed_by_state[row[0]] += 1

    stats = {
        "source_rows": len(source_values),
        "duplicate_source_keys": duplicate_sources,
        "rows_changed": rows_changed,
        "cells_copied": cells_copied,
        "missing_source_rows": missing_source_rows,
    }
    return stats, rows_changed_by_state


def main() -> None:
    args = parse_args()
    input_path = args.csv_path.expanduser()

    if args.in_place and args.output:
        raise SystemExit("Use either --in-place or --output, not both.")

    if not input_path.exists():
        raise SystemExit(f"Input CSV does not exist: {input_path}")

    output_path = (
        input_path
        if args.in_place
        else args.output or default_output_path(input_path, args.source_state)
    )
    line_terminator = detect_line_terminator(input_path)
    rows = load_csv(input_path)
    stats, rows_changed_by_state = copy_fulld_from_state(rows, args.source_state)

    backup_path = None
    if args.in_place:
        backup_path = make_backup(input_path, args.backup_suffix)

    write_csv(output_path, rows, line_terminator)

    print(f"Input: {input_path}")
    print(f"Output: {output_path}")
    if backup_path is not None:
        print(f"Backup: {backup_path}")
    print(f"Source state: {args.source_state}")
    print(f"Source rows with Full-D: {stats['source_rows']}")
    print(f"Rows changed: {stats['rows_changed']}")
    print(f"Rows changed by State: {dict(rows_changed_by_state)}")
    print(f"Full-D cells copied: {stats['cells_copied']}")
    print(f"Rows without matching source: {stats['missing_source_rows']}")
    if stats["duplicate_source_keys"]:
        print(f"Warning: duplicate source keys: {stats['duplicate_source_keys']}")


if __name__ == "__main__":
    main()
