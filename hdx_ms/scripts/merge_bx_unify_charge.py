#!/usr/bin/env python3
"""
Merge a Non-BX peptide pool CSV with a BX-only CSV while unifying charge state.

The output contains one row per peptide identity from the Non-BX file. Peptide
identity is defined by the metadata columns except Charge:

    State, Protein, Start, End, Sequence, Search RT, Max D

For each peptide identity, this script chooses one representative Non-BX charge
state, then appends BX values from BX-only only when the same charge state exists.
If BX-only does not contain that peptide at the selected charge, the BX columns
are left blank.
"""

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
    'data/AAV8_NaCl_CaCl2_MgCl2_RemoveNoUsable＿N3_finalver_Pool_BX_charge_unified.csv'
)

# Column positions in these HDX peptide-pool CSVs.
CHARGE_COL = 6
METADATA_WIDTH = 8
IDENTITY_COLS = (0, 1, 2, 3, 4, 5, 7)  # exclude Charge, keep Max D


def read_csv(path: Path) -> list[list[str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.reader(handle))


def normalize_width(row: list[str], width: int) -> list[str]:
    return row + [""] * (width - len(row))


def peptide_identity(row: list[str]) -> tuple[str, ...]:
    return tuple(row[index] for index in IDENTITY_COLS)


def full_charge_key(row: list[str]) -> tuple[str, ...]:
    return tuple(row[:METADATA_WIDTH])


def nonempty_measurement_count(row: list[str]) -> int:
    return sum(1 for value in row[METADATA_WIDTH:] if value != "")


def choose_representative(rows: list[tuple[int, list[str]]]) -> tuple[int, list[str]]:
    """Pick one Non-BX row per peptide.

    If a peptide has multiple Non-BX charge states, choose the row with the most
    populated measurement cells. Ties preserve the original file order.
    """
    return max(rows, key=lambda item: (nonempty_measurement_count(item[1]), -item[0]))


def build_bx_lookup(bx_rows: list[list[str]], bx_width: int) -> dict[tuple[str, ...], list[str]]:
    lookup: dict[tuple[str, ...], list[str]] = {}
    for row in bx_rows[2:]:
        if not any(row):
            continue
        row = normalize_width(row, bx_width)
        key = full_charge_key(row)
        if not any(key):
            continue
        lookup[key] = row[METADATA_WIDTH:]
    return lookup


def merge_charge_unified(non_bx_path: Path, bx_only_path: Path, output_path: Path) -> dict[str, int]:
    non_bx_rows = read_csv(non_bx_path)
    bx_rows = read_csv(bx_only_path)

    if len(non_bx_rows) < 2 or len(bx_rows) < 2:
        raise ValueError("Both CSV files must contain the two header rows used by HDExaminer exports.")

    non_bx_width = len(non_bx_rows[0])
    bx_width = len(bx_rows[0])
    bx_extra_width = bx_width - METADATA_WIDTH

    bx_lookup = build_bx_lookup(bx_rows, bx_width)

    grouped_non_bx: dict[tuple[str, ...], list[tuple[int, list[str]]]] = defaultdict(list)
    for index, row in enumerate(non_bx_rows[2:]):
        if not any(row):
            continue
        row = normalize_width(row, non_bx_width)
        grouped_non_bx[peptide_identity(row)].append((index, row))

    output_rows = [
        non_bx_rows[0] + bx_rows[0][METADATA_WIDTH:],
        non_bx_rows[1] + bx_rows[1][METADATA_WIDTH:],
    ]

    matched_bx = 0
    missing_bx = 0
    collapsed_non_bx_rows = 0

    for identity in grouped_non_bx:
        candidates = grouped_non_bx[identity]
        _, chosen_non_bx = choose_representative(candidates)
        collapsed_non_bx_rows += len(candidates) - 1

        bx_extra = bx_lookup.get(full_charge_key(chosen_non_bx))
        if bx_extra is None:
            bx_extra = [""] * bx_extra_width
            missing_bx += 1
        else:
            matched_bx += 1

        output_rows.append(chosen_non_bx[:non_bx_width] + bx_extra)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="", encoding="utf-8-sig") as handle:
        csv.writer(handle).writerows(output_rows)

    return {
        "output_rows_including_headers": len(output_rows),
        "output_data_rows": len(output_rows) - 2,
        "output_columns": len(output_rows[0]),
        "unique_non_bx_peptides": len(grouped_non_bx),
        "collapsed_non_bx_charge_rows": collapsed_non_bx_rows,
        "matched_bx_rows": matched_bx,
        "missing_bx_rows_left_blank": missing_bx,
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Merge Non-BX and BX-only CSVs while unifying BX to the Non-BX charge state."
    )
    parser.add_argument("--non-bx", type=Path, default=DEFAULT_NON_BX, help="Non-BX Pool CSV path.")
    parser.add_argument("--bx-only", type=Path, default=DEFAULT_BX_ONLY, help="BX-only CSV path.")
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT, help="Output merged CSV path.")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    summary = merge_charge_unified(args.non_bx, args.bx_only, args.output)
    print(f"Saved: {args.output}")
    for key, value in summary.items():
        print(f"{key}: {value}")


if __name__ == "__main__":
    main()
