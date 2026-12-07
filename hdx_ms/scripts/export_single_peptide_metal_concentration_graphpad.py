#!/usr/bin/env python3
"""Export one peptide metal-concentration data in GraphPad-friendly CSV files.

The input is an HDExaminer-style peptide-pool CSV with a timepoint header row
above the field header row. The script keeps N1/N2/N3 replicate #D values for a
single peptide/state without averaging and writes control information separately.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
from pathlib import Path
from statistics import mean, stdev


BASE_COLUMNS = ["State", "Protein", "Start", "End", "Sequence", "Search RT", "Charge", "Max D"]
T_99_TWO_TAILED_BY_DF = {
    1: 63.656741,
    2: 9.924843,
    3: 5.840909,
    4: 4.604095,
    5: 4.032143,
    6: 3.707428,
    7: 3.499483,
    8: 3.355387,
    9: 3.249836,
    10: 3.169273,
}
DEFAULT_METAL_TIMEPOINTS = {
    "MgCl2": {
        100.0: 1.0,
        200.0: 2.0,
        500.0: 5.0,
        1000.0: 10.0,
        1200.0: 20.0,
    },
    "CaCl2": {
        1800.0: 0.01,
        2001.0: 0.1,
        2500.0: 0.5,
        3100.0: 1.0,
        4200.0: 2.0,
    },
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Export GraphPad-style metal concentration CSVs for one peptide."
    )
    parser.add_argument("csv_path", type=Path, help="HDExaminer-style input CSV.")
    parser.add_argument("--sequence", required=True, help="Exact peptide sequence.")
    parser.add_argument("--state", required=True, help="Protein State / State in the CSV.")
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Output directory. Default: same directory as input CSV.",
    )
    parser.add_argument(
        "--control-time",
        type=float,
        default=10.0,
        help="Pseudo timepoint used as control/non-metal. Default: 10.",
    )
    return parser.parse_args()


def safe_filename_part(value: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", str(value)).strip("_")
    return cleaned or "value"


def to_float(value: str | None, default: float | None = None) -> float | None:
    if value in (None, "", "n/a", "N/A"):
        return default
    return float(value)


def sample_sd(values: list[float]) -> float:
    return stdev(values) if len(values) > 1 else 0.0


def t_critical_99_two_tailed(n: int) -> float:
    df = n - 1
    if df < 1:
        return float("nan")
    if df in T_99_TWO_TAILED_BY_DF:
        return T_99_TWO_TAILED_BY_DF[df]
    return 2.575829


def ci_99(values: list[float]) -> tuple[float, float, float]:
    if not values:
        return (float("nan"), float("nan"), float("nan"))
    value_mean = mean(values)
    if len(values) < 2:
        return (value_mean, value_mean, 0.0)
    sd = sample_sd(values)
    half_width = t_critical_99_two_tailed(len(values)) * sd / math.sqrt(len(values))
    return value_mean - half_width, value_mean + half_width, half_width


def time_to_seconds(label: str) -> float | None:
    label = str(label).strip()
    if not label or label.lower() == "full-d":
        return None
    if label[-1].lower() in {"s", "m", "h", "d"}:
        value = float(label[:-1])
        unit = label[-1].lower()
    else:
        value = float(label)
        unit = "s"
    return value * {"s": 1.0, "m": 60.0, "h": 3600.0, "d": 86400.0}[unit]


def read_hdxexaminer_csv(csv_path: Path) -> tuple[list[list[str]], int, list[str], list[str]]:
    with csv_path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.reader(handle))

    field_header_index = None
    for index, row in enumerate(rows):
        if [cell.strip() for cell in row[: len(BASE_COLUMNS)]] == BASE_COLUMNS:
            field_header_index = index
            break
    if field_header_index is None:
        raise ValueError("HDExaminer-style field header row was not found.")
    if field_header_index == 0:
        raise ValueError("Timepoint header row is missing above the field header row.")

    return rows, field_header_index, rows[field_header_index - 1], rows[field_header_index]


def find_time_value_columns(time_header: list[str], field_header: list[str]) -> list[tuple[float, int]]:
    current_time = None
    columns: list[tuple[float, int]] = []
    for col in range(max(len(time_header), len(field_header))):
        top = time_header[col].strip() if col < len(time_header) else ""
        if top:
            current_time = top
        field = field_header[col].strip() if col < len(field_header) else ""
        if col < len(BASE_COLUMNS) or current_time is None or current_time.lower() == "full-d":
            continue
        if field == "#D":
            seconds = time_to_seconds(current_time)
            if seconds is not None:
                columns.append((seconds, col))
    return columns


def load_peptide_rows(
    csv_path: Path,
    sequence: str,
    state: str,
) -> tuple[list[dict[str, object]], tuple[str, str, int, int, str]]:
    rows, field_header_index, time_header, field_header = read_hdxexaminer_csv(csv_path)
    value_columns = find_time_value_columns(time_header, field_header)
    if not value_columns:
        raise ValueError("No #D timepoint columns were found.")

    matches = [
        row
        for row in rows[field_header_index + 1 :]
        if len(row) > 7 and row[0].strip() == state and row[4].strip() == sequence
    ]
    if not matches:
        available_states = sorted(
            {row[0].strip() for row in rows[field_header_index + 1 :] if len(row) > 4 and row[4].strip()}
        )
        raise ValueError(
            f"Peptide not found: {sequence!r}, State={state!r}. "
            f"Available states: {available_states}"
        )

    identities = {
        (row[1].strip(), int(float(row[2])), int(float(row[3])))
        for row in matches
    }
    if len(identities) != 1:
        raise ValueError(
            "The sequence matched multiple residue ranges: "
            + ", ".join(f"{protein} {start}-{end}" for protein, start, end in sorted(identities))
        )
    protein, start, end = next(iter(identities))

    values_by_time: dict[float, list[float]] = {}
    for row in matches:
        for time_s, col in value_columns:
            if col < len(row):
                value = to_float(row[col])
                if value is not None:
                    values_by_time.setdefault(time_s, []).append(value)

    peptide_rows: list[dict[str, object]] = []
    for time_s, values in sorted(values_by_time.items()):
        peptide_rows.append(
            {
                "time_s": time_s,
                "n": len(values),
                "replicates": values,
            }
        )
    return peptide_rows, (state, protein, start, end, sequence)


def build_series(
    peptide_rows: list[dict[str, object]],
    control_time: float,
    metal_timepoints: dict[str, dict[float, float]] = DEFAULT_METAL_TIMEPOINTS,
) -> dict[str, list[dict[str, object]]]:
    rows_by_time = {float(row["time_s"]): row for row in peptide_rows}
    control = rows_by_time.get(float(control_time))
    if control is None:
        raise ValueError(
            f"Control timepoint ({control_time:g} sec) is missing. "
            f"Available timepoints: {sorted(rows_by_time)}"
        )

    control_point = {
        "concentration": 0.0,
        "replicates": list(control["replicates"]),
    }

    series: dict[str, list[dict[str, object]]] = {}
    for metal, mapping in metal_timepoints.items():
        points = [control_point.copy()]
        for timepoint, concentration in mapping.items():
            row = rows_by_time.get(float(timepoint))
            if row is None:
                raise ValueError(
                    f"Missing {metal} timepoint: {timepoint:g} sec. "
                    f"Available timepoints: {sorted(rows_by_time)}"
                )
            points.append(
                {
                    "concentration": concentration,
                    "replicates": list(row["replicates"]),
                }
            )
        series[metal] = sorted(points, key=lambda point: point["concentration"])
    return series


def output_paths(
    csv_path: Path,
    identity: tuple[str, str, int, int, str],
    output_dir: Path,
) -> tuple[Path, Path]:
    state, _protein, start, end, sequence = identity
    stem = (
        f"{csv_path.stem}_"
        f"{start}-{end}_"
        f"{safe_filename_part(sequence)}_"
        f"{safe_filename_part(state)}"
    )
    return (
        output_dir / f"{stem}_metal_concentration_graphpad.csv",
        output_dir / f"{stem}_control.csv",
    )


def write_graphpad_csv(path: Path, series: dict[str, list[dict[str, object]]]) -> None:
    concentrations = sorted(
        {
            point["concentration"]
            for points in series.values()
            for point in points
            if point["concentration"] != 0
        }
    )
    by_metal_conc = {
        metal: {point["concentration"]: point for point in points if point["concentration"] != 0}
        for metal, points in series.items()
    }
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "Concentration (mM)",
                "CaCl2 N1",
                "CaCl2 N2",
                "CaCl2 N3",
                "MgCl2 N1",
                "MgCl2 N2",
                "MgCl2 N3",
            ]
        )
        for concentration in concentrations:
            row = [f"{concentration:g}"]
            for metal in ("CaCl2", "MgCl2"):
                point = by_metal_conc.get(metal, {}).get(concentration)
                if point is None:
                    row.extend(["", "", ""])
                else:
                    replicates = list(point["replicates"])
                    row.extend(
                        f"{replicates[index]:.6g}" if index < len(replicates) else ""
                        for index in range(3)
                    )
            writer.writerow(row)


def write_control_csv(
    path: Path,
    peptide_rows: list[dict[str, object]],
    identity: tuple[str, str, int, int, str],
    control_time: float,
) -> None:
    state, protein, start, end, sequence = identity
    control = next(row for row in peptide_rows if float(row["time_s"]) == float(control_time))
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "State",
                "Protein",
                "Start",
                "End",
                "Sequence",
                "Control time (sec)",
                "Control mean #D",
                "Control SD",
                "Control 99% CI low",
                "Control 99% CI high",
                "Control 99% CI half-width",
                "Control N1",
                "Control N2",
                "Control N3",
            ]
        )
        replicates = list(control["replicates"])
        control_mean = mean(replicates)
        control_sd = sample_sd(replicates)
        ci_low, ci_high, ci_half_width = ci_99(replicates)
        writer.writerow(
            [
                state,
                protein,
                start,
                end,
                sequence,
                f"{control_time:g}",
                f"{control_mean:.6g}",
                f"{control_sd:.6g}",
                f"{ci_low:.6g}",
                f"{ci_high:.6g}",
                f"{ci_half_width:.6g}",
                *(f"{replicates[index]:.6g}" if index < len(replicates) else "" for index in range(3)),
            ]
        )


def export_files(
    csv_path: Path,
    sequence: str,
    state: str,
    output_dir: Path | None = None,
    control_time: float = 10.0,
) -> tuple[Path, Path]:
    output_dir = output_dir or csv_path.parent
    output_dir.mkdir(parents=True, exist_ok=True)

    peptide_rows, identity = load_peptide_rows(csv_path, sequence, state)
    series = build_series(peptide_rows, control_time)
    graphpad_path, control_path = output_paths(csv_path, identity, output_dir)
    write_graphpad_csv(graphpad_path, series)
    write_control_csv(control_path, peptide_rows, identity, control_time)
    return graphpad_path, control_path


def main() -> None:
    args = parse_args()
    graphpad_path, control_path = export_files(
        csv_path=args.csv_path,
        sequence=args.sequence,
        state=args.state,
        output_dir=args.output_dir,
        control_time=args.control_time,
    )
    print(f"Wrote GraphPad CSV: {graphpad_path}")
    print(f"Wrote control CSV: {control_path}")


if __name__ == "__main__":
    main()
