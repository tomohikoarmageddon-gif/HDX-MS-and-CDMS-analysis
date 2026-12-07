from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path


DEFAULT_NON_BX = Path(
    'data/AAV8_NaCl_CaCl2_MgCl2_RemoveNoUsable＿N3_finalver_Pool.csv'
)
DEFAULT_BX_ONLY = Path(
    'data/AAV8_NaCl_CaCl2_MgCl2_RemoveNoUsable＿N3_finalver_Pool_BX_only.csv'
)
DEFAULT_OUTPUT = Path(
    'data/AAV8_NaCl_CaCl2_MgCl2_RemoveNoUsable＿N3_finalver_Pool_BX_merged_aligned.csv'
)

IDENTITY_COLUMNS = (0, 1, 2, 3, 4)  # State, Protein, Start, End, Sequence
CHARGE_COLUMN = 6
DATA_START_COLUMN = 8
METADATA_WIDTH = 8
FULL_D_GROUP_NAME = "Full-D"
FULL_D_GROUP_WIDTH = 6


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Merge Non-BX and BX-only CSVs, then align BX/Full-D charge states."
    )
    parser.add_argument("--non-bx", type=Path, default=DEFAULT_NON_BX, help="Non-BX Pool CSV path.")
    parser.add_argument("--bx-only", type=Path, default=DEFAULT_BX_ONLY, help="BX-only CSV path.")
    parser.add_argument("-o", "--output", type=Path, default=DEFAULT_OUTPUT, help="Output CSV path.")
    return parser.parse_args()


def detect_line_terminator(path: Path) -> str:
    sample = path.read_bytes()[:65536]
    if b"\r\n" in sample:
        return "\r\n"
    if b"\r" in sample:
        return "\r"
    return "\n"


def load_csv(path: Path) -> list[list[str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.reader(handle))


def write_csv(path: Path, rows: list[list[str]], line_terminator: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.writer(handle, lineterminator=line_terminator)
        writer.writerows(rows)


def normalize_width(row: list[str], width: int) -> list[str]:
    return row + [""] * (width - len(row))


def full_charge_key(row: list[str]) -> tuple[str, ...]:
    return tuple(row[:METADATA_WIDTH])


def has_any_value(row: list[str], columns: list[int]) -> bool:
    return any(column < len(row) and row[column] != "" for column in columns)


def find_full_d_columns(top_header: list[str]) -> list[int]:
    columns: list[int] = []
    for start_column, value in enumerate(top_header):
        if value == FULL_D_GROUP_NAME:
            columns.extend(range(start_column, start_column + FULL_D_GROUP_WIDTH))
    return columns


def merge_non_bx_with_bx_only(
    non_bx_rows: list[list[str]],
    bx_rows: list[list[str]],
) -> tuple[list[list[str]], dict[str, int]]:
    if len(non_bx_rows) < 2 or len(bx_rows) < 2:
        raise ValueError("Both CSV files must contain two header rows.")

    non_bx_width = len(non_bx_rows[0])
    bx_width = len(bx_rows[0])
    bx_extra_width = bx_width - METADATA_WIDTH

    bx_lookup: dict[tuple[str, ...], list[str]] = {}
    for row in bx_rows[2:]:
        if not any(row):
            continue
        row = normalize_width(row, bx_width)
        key = full_charge_key(row)
        if not any(key):
            continue
        bx_lookup[key] = row[METADATA_WIDTH:]

    merged_rows = [
        non_bx_rows[0] + bx_rows[0][METADATA_WIDTH:],
        non_bx_rows[1] + bx_rows[1][METADATA_WIDTH:],
    ]

    matched_bx = 0
    missing_bx = 0
    input_data_rows = 0

    for row in non_bx_rows[2:]:
        if not any(row):
            continue
        input_data_rows += 1
        row = normalize_width(row, non_bx_width)
        bx_extra = bx_lookup.get(full_charge_key(row))
        if bx_extra is None:
            bx_extra = [""] * bx_extra_width
            missing_bx += 1
        else:
            matched_bx += 1
        merged_rows.append(row[:non_bx_width] + bx_extra)

    return merged_rows, {
        "non_bx_data_rows": input_data_rows,
        "merged_data_rows": len(merged_rows) - 2,
        "merged_columns": len(merged_rows[0]),
        "matched_bx_rows": matched_bx,
        "missing_bx_rows_left_blank": missing_bx,
    }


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
        "aligned_rows_changed": rows_changed,
        "aligned_groups_changed": groups_changed,
        "aligned_full_d_cells_cleared": cells_cleared,
    }


def main() -> None:
    args = parse_args()

    if not args.non_bx.exists():
        raise SystemExit(f"Non-BX CSV does not exist: {args.non_bx}")
    if not args.bx_only.exists():
        raise SystemExit(f"BX-only CSV does not exist: {args.bx_only}")

    line_terminator = detect_line_terminator(args.non_bx)
    non_bx_rows = load_csv(args.non_bx)
    bx_rows = load_csv(args.bx_only)

    merged_rows, merge_stats = merge_non_bx_with_bx_only(non_bx_rows, bx_rows)
    align_stats = align_bx_full_d_charge(merged_rows)
    write_csv(args.output, merged_rows, line_terminator)

    print(f"Non-BX: {args.non_bx}")
    print(f"BX-only: {args.bx_only}")
    print(f"Output: {args.output}")
    for key, value in {**merge_stats, **align_stats}.items():
        print(f"{key}: {value}")


if __name__ == "__main__":
    main()
