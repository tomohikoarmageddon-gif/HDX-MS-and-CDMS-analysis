from __future__ import annotations

import argparse
import csv
import shutil
from collections import defaultdict
from datetime import datetime
from pathlib import Path


# Same peptide definition as the reference align_fulld_charge.py script.
# State, Protein, Start, End, Sequence
IDENTITY_COLUMNS = (0, 1, 2, 3, 4)
CHARGE_COLUMN = 6
DATA_START_COLUMN = 8
FULL_D_GROUP_NAME = "Full-D"
FULL_D_GROUP_WIDTH = 6


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Align BX/Full-D charge states to Non-BX rows by clearing Full-D "
            "values from duplicate-charge peptide rows whose other timepoints "
            "are already empty."
        )
    )
    parser.add_argument("csv_path", type=Path, help="Input merged peptide-pool CSV.")
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        help=(
            "Output CSV path. If omitted, writes '<input>_BX_charge_aligned.csv' "
            "unless --in-place is used."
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
            "'.bak_BX_charge_YYYYMMDD_HHMMSS'."
        ),
    )
    return parser.parse_args()


def has_any_value(row: list[str], columns: list[int]) -> bool:
    return any(column < len(row) and row[column] != "" for column in columns)


def detect_line_terminator(path: Path) -> str:
    sample = path.read_bytes()[:65536]
    if b"\r\n" in sample:
        return "\r\n"
    if b"\r" in sample:
        return "\r"
    return "\n"


def default_output_path(input_path: Path) -> Path:
    return input_path.with_name(f"{input_path.stem}_BX_charge_aligned{input_path.suffix}")


def find_full_d_columns(top_header: list[str]) -> list[int]:
    columns: list[int] = []
    for start_column, value in enumerate(top_header):
        if value == FULL_D_GROUP_NAME:
            columns.extend(range(start_column, start_column + FULL_D_GROUP_WIDTH))
    return columns


def align_bx_full_d_charge(rows: list[list[str]]) -> dict[str, int]:
    if len(rows) < 2:
        raise ValueError("CSV must contain two header rows.")

    top_header = rows[0]
    second_header = rows[1]
    full_d_columns = find_full_d_columns(top_header)
    if not full_d_columns:
        raise ValueError("Could not find any Full-D column groups in the first header row.")

    full_d_column_set = set(full_d_columns)
    non_full_d_columns = [
        column
        for column in range(DATA_START_COLUMN, len(second_header))
        if column not in full_d_column_set
    ]

    peptide_groups: dict[tuple[str, ...], list[list[str]]] = defaultdict(list)
    for row in rows[2:]:
        key = tuple(row[column] if column < len(row) else "" for column in IDENTITY_COLUMNS)
        peptide_groups[key].append(row)

    rows_changed = 0
    cells_cleared = 0
    groups_changed = 0

    for group_rows in peptide_groups.values():
        charges = {
            row[CHARGE_COLUMN] if CHARGE_COLUMN < len(row) else ""
            for row in group_rows
        }
        if len(charges) <= 1:
            continue

        group_changed = False
        for row in group_rows:
            has_non_full_d = has_any_value(row, non_full_d_columns)
            has_full_d = has_any_value(row, full_d_columns)
            if has_non_full_d or not has_full_d:
                continue

            rows_changed += 1
            group_changed = True
            for column in full_d_columns:
                if column < len(row) and row[column] != "":
                    row[column] = ""
                    cells_cleared += 1

        if group_changed:
            groups_changed += 1

    return {
        "rows_changed": rows_changed,
        "groups_changed": groups_changed,
        "cells_cleared": cells_cleared,
    }


def load_csv(path: Path) -> list[list[str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.reader(handle))


def write_csv(path: Path, rows: list[list[str]], line_terminator: str) -> None:
    with path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.writer(handle, lineterminator=line_terminator)
        writer.writerows(rows)


def make_backup(input_path: Path, suffix: str | None) -> Path:
    if suffix is None:
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        suffix = f".bak_BX_charge_{timestamp}"

    backup_path = input_path.with_name(f"{input_path.name}{suffix}")
    shutil.copy2(input_path, backup_path)
    return backup_path


def main() -> None:
    args = parse_args()
    input_path = args.csv_path.expanduser()

    if args.in_place and args.output:
        raise SystemExit("Use either --in-place or --output, not both.")

    if not input_path.exists():
        raise SystemExit(f"Input CSV does not exist: {input_path}")

    output_path = input_path if args.in_place else (args.output or default_output_path(input_path))
    line_terminator = detect_line_terminator(input_path)
    rows = load_csv(input_path)
    stats = align_bx_full_d_charge(rows)

    backup_path = None
    if args.in_place:
        backup_path = make_backup(input_path, args.backup_suffix)

    write_csv(output_path, rows, line_terminator)

    print(f"Input: {input_path}")
    print(f"Output: {output_path}")
    if backup_path is not None:
        print(f"Backup: {backup_path}")
    print(f"Rows changed: {stats['rows_changed']}")
    print(f"Groups changed: {stats['groups_changed']}")
    print(f"Full-D cells cleared: {stats['cells_cleared']}")


if __name__ == "__main__":
    main()
