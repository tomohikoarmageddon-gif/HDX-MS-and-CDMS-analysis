#!/usr/bin/env python3
"""Analyze DSF thermal shift assay CSV files.

The input format expected here is the NanoTemper-style export where each
capillary has repeated columns:

    Temperature for Cap.N, Ratio 350 nm / 330 nm for Cap.N,
    Temperature for Cap.N, Turbidity for Cap.N

Each capillary is normalized with the minimum 350/330 ratio at 40-50 degC
and the maximum 350/330 ratio at 80-85 degC. Tm is estimated from the first
derivative of the smoothed normalized curve.
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import re
import sys
from dataclasses import dataclass
from pathlib import Path


WORKSPACE_DEPS = Path('data/.python_deps')
HOMEBREW_PYTHON = Path("/opt/homebrew/opt/python@3.12/bin/python3.12")
DEFAULT_INPUT = Path(
    'data/AAV8WT_Empty_meltscan.csv'
)
DEFAULT_OUTPUT = Path('data/dsf_analysis')
PLOT_TEMP_RANGE = (40.0, 85.0)


if sys.version_info < (3, 12) and HOMEBREW_PYTHON.exists():
    env = os.environ.copy()
    env["PYTHONPATH"] = str(WORKSPACE_DEPS)
    env.setdefault("MPLCONFIGDIR", "/private/tmp/matplotlib")
    os.execve(str(HOMEBREW_PYTHON), [str(HOMEBREW_PYTHON), *sys.argv], env)

if WORKSPACE_DEPS.exists():
    sys.path.insert(0, str(WORKSPACE_DEPS))

try:
    import numpy as np
    import matplotlib

    if "--no-show" in sys.argv:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except Exception as exc:  # pragma: no cover - this is an environment guard.
    print("Required packages could not be imported.", file=sys.stderr)
    print(f"Python: {sys.executable}", file=sys.stderr)
    print(f"Error: {exc}", file=sys.stderr)
    print("", file=sys.stderr)
    print("Run with the Homebrew Python used by this workspace:", file=sys.stderr)
    print(
        'PYTHONPATH=~/Documents/Playground/.python_deps MPLCONFIGDIR=/private/tmp/matplotlib python3 ~/Thermal_Shift_Assay_byDSF.py',
        file=sys.stderr,
    )
    raise SystemExit(1)


@dataclass
class Curve:
    capillary: int
    temperature: np.ndarray
    ratio: np.ndarray
    normalized_ratio: np.ndarray
    smoothed_ratio: np.ndarray
    derivative: np.ndarray
    turbidity: np.ndarray | None
    tm: float
    derivative_at_tm: float


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Analyze thermal shift assay DSF data and estimate Tm."
    )
    parser.add_argument(
        "csv_file",
        nargs="?",
        type=Path,
        default=DEFAULT_INPUT,
        help="Input DSF CSV file.",
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT,
        help="Directory for result CSV and figures.",
    )
    parser.add_argument(
        "--smooth-window",
        type=int,
        default=None,
        help="Deprecated shortcut: set both ratio and derivative smoothing windows.",
    )
    parser.add_argument(
        "--ratio-smooth-window",
        type=int,
        default=30,
        help="Moving-average window for the 350/330 ratio curve.",
    )
    parser.add_argument(
        "--derivative-smooth-window",
        type=int,
        default=30,
        help="Moving-average window for the first derivative curve.",
    )
    parser.add_argument(
        "--min-temp",
        type=float,
        default=None,
        help="Optional lower temperature bound for Tm search.",
    )
    parser.add_argument(
        "--max-temp",
        type=float,
        default=None,
        help="Optional upper temperature bound for Tm search.",
    )
    parser.add_argument(
        "--no-show",
        action="store_true",
        help="Save plots without opening a plot window.",
    )
    return parser.parse_args()


def clean_header(text: str) -> str:
    return text.replace("\ufeff", "").replace("\ufffd", "").strip()


def to_float(value: str) -> float:
    value = value.strip()
    if not value:
        return math.nan
    try:
        return float(value)
    except ValueError:
        return math.nan


def read_raw_csv(path: Path) -> tuple[list[str], list[list[float]]]:
    with path.open("r", encoding="utf-8-sig", errors="replace", newline="") as handle:
        reader = csv.reader(handle)
        headers = [clean_header(cell) for cell in next(reader)]
        rows = [[to_float(cell) for cell in row] for row in reader]
    return headers, rows


def discover_capillary_columns(headers: list[str]) -> dict[int, dict[str, int]]:
    caps: dict[int, dict[str, int]] = {}
    for idx, header in enumerate(headers):
        match = re.search(r"Cap\.(\d+)", header)
        if not match:
            continue
        cap = int(match.group(1))
        lower = header.lower()
        if "temperature" in lower:
            kind = "temperature"
        elif "ratio" in lower:
            kind = "ratio"
        elif "turbidity" in lower:
            kind = "turbidity"
        else:
            continue

        cap_cols = caps.setdefault(cap, {})
        if kind == "temperature":
            cap_cols.setdefault("temperature", idx)
        else:
            cap_cols[kind] = idx
    return caps


def moving_average(values: np.ndarray, window: int) -> np.ndarray:
    if window < 3 or len(values) < window:
        return values
    if window % 2 == 0:
        window += 1
    kernel = np.ones(window, dtype=float) / window
    pad = window // 2
    padded = np.pad(values, (pad, pad), mode="edge")
    return np.convolve(padded, kernel, mode="valid")


def normalize_ratio(
    temperature: np.ndarray,
    ratio: np.ndarray,
    low_range: tuple[float, float] = (40.0, 50.0),
    high_range: tuple[float, float] = (80.0, 85.0),
) -> np.ndarray:
    low_mask = (temperature >= low_range[0]) & (temperature <= low_range[1])
    high_mask = (temperature >= high_range[0]) & (temperature <= high_range[1])
    if not np.any(low_mask):
        raise ValueError(f"No points found in normalization low range {low_range}.")
    if not np.any(high_mask):
        raise ValueError(f"No points found in normalization high range {high_range}.")

    low_value = np.nanmin(ratio[low_mask])
    high_value = np.nanmax(ratio[high_mask])
    denominator = high_value - low_value
    if not np.isfinite(denominator) or abs(denominator) < 1e-12:
        raise ValueError("Normalization range has zero or invalid span.")
    return (ratio - low_value) / denominator


def smooth_and_estimate_tm(
    temperature: np.ndarray,
    normalized_ratio: np.ndarray,
    ratio_smooth_window: int,
    derivative_smooth_window: int,
    min_temp: float | None,
    max_temp: float | None,
) -> tuple[float, float, np.ndarray, np.ndarray]:
    smoothed = moving_average(normalized_ratio, ratio_smooth_window)
    raw_derivative = np.gradient(smoothed, temperature)
    derivative = moving_average(raw_derivative, derivative_smooth_window)
    search_mask = np.isfinite(derivative)
    if min_temp is not None:
        search_mask &= temperature >= min_temp
    if max_temp is not None:
        search_mask &= temperature <= max_temp
    if not np.any(search_mask):
        raise ValueError("No data points remain in the requested temperature range.")

    candidate_indices = np.flatnonzero(search_mask)
    tm_idx = candidate_indices[np.argmax(np.abs(derivative[candidate_indices]))]
    return float(temperature[tm_idx]), float(derivative[tm_idx]), smoothed, derivative


def build_curves(
    headers: list[str],
    rows: list[list[float]],
    ratio_smooth_window: int,
    derivative_smooth_window: int,
    min_temp: float | None,
    max_temp: float | None,
) -> list[Curve]:
    data = np.array(rows, dtype=float)
    caps = discover_capillary_columns(headers)
    curves: list[Curve] = []

    for cap, columns in sorted(caps.items()):
        if "temperature" not in columns or "ratio" not in columns:
            continue
        temp = data[:, columns["temperature"]]
        ratio = data[:, columns["ratio"]]
        turbidity = data[:, columns["turbidity"]] if "turbidity" in columns else None
        keep = np.isfinite(temp) & np.isfinite(ratio)
        temp = temp[keep]
        ratio = ratio[keep]
        if turbidity is not None:
            turbidity = turbidity[keep]
        if len(temp) < 5:
            continue

        order = np.argsort(temp)
        temp = temp[order]
        ratio = ratio[order]
        if turbidity is not None:
            turbidity = turbidity[order]

        unique_temp, unique_idx = np.unique(temp, return_index=True)
        temp = unique_temp
        ratio = ratio[unique_idx]
        if turbidity is not None:
            turbidity = turbidity[unique_idx]

        normalized_ratio = normalize_ratio(temp, ratio)
        tm, derivative_at_tm, smoothed_ratio, derivative = smooth_and_estimate_tm(
            temp,
            normalized_ratio,
            ratio_smooth_window,
            derivative_smooth_window,
            min_temp,
            max_temp,
        )
        curves.append(
            Curve(
                cap,
                temp,
                ratio,
                normalized_ratio,
                smoothed_ratio,
                derivative,
                turbidity,
                tm,
                derivative_at_tm,
            )
        )

    return curves


def plot_ratio_curves(curves: list[Curve], output_dir: Path, show: bool) -> Path:
    output_path = output_dir / "ratio_curves.png"
    fig, ax = plt.subplots(figsize=(12, 7), constrained_layout=True)
    for curve in curves:
        ax.plot(
            curve.temperature,
            curve.smoothed_ratio,
            linewidth=1.1,
            label=f"Cap.{curve.capillary}",
        )
        ax.axvline(curve.tm, color="0.3", linewidth=0.5, alpha=0.2)
    ax.set_xlabel("Temperature (degC)")
    ax.set_ylabel("Normalized 350/330 ratio")
    ax.set_title("Normalized and smoothed DSF melt curves")
    ax.set_xlim(PLOT_TEMP_RANGE)
    if len(curves) <= 24:
        ax.legend(ncol=3, fontsize=8)
    fig.savefig(output_path, dpi=200)
    if not show:
        plt.close(fig)
    return output_path


def plot_derivative_curves(curves: list[Curve], output_dir: Path, show: bool) -> Path:
    output_path = output_dir / "first_derivative_curves.png"
    fig, ax = plt.subplots(figsize=(12, 7), constrained_layout=True)
    for curve in curves:
        ax.plot(
            curve.temperature,
            curve.derivative,
            linewidth=1.1,
            label=f"Cap.{curve.capillary}",
        )
        ax.plot(curve.tm, curve.derivative_at_tm, marker="o", markersize=3)
    ax.axhline(0, color="0.25", linewidth=0.8)
    ax.set_xlabel("Temperature (degC)")
    ax.set_ylabel("d(Normalized 350/330 ratio) / dT")
    ax.set_title("First derivative of normalized DSF melt curves")
    ax.set_xlim(PLOT_TEMP_RANGE)
    if len(curves) <= 24:
        ax.legend(ncol=3, fontsize=8)
    fig.savefig(output_path, dpi=200)
    if not show:
        plt.close(fig)
    return output_path


def main() -> int:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    if args.smooth_window is not None:
        args.ratio_smooth_window = args.smooth_window
        args.derivative_smooth_window = args.smooth_window

    headers, rows = read_raw_csv(args.csv_file)
    curves = build_curves(
        headers,
        rows,
        ratio_smooth_window=args.ratio_smooth_window,
        derivative_smooth_window=args.derivative_smooth_window,
        min_temp=args.min_temp,
        max_temp=args.max_temp,
    )
    if not curves:
        print("No capillary ratio curves were found.", file=sys.stderr)
        return 1

    show_plots = not args.no_show
    ratio_plot = plot_ratio_curves(curves, args.output_dir, show_plots)
    derivative_plot = plot_derivative_curves(curves, args.output_dir, show_plots)

    print(f"Analyzed {len(curves)} capillaries", flush=True)
    print(
        "Smoothing windows: "
        f"ratio={args.ratio_smooth_window}, "
        f"derivative={args.derivative_smooth_window}",
        flush=True,
    )
    print(f"Ratio plot: {ratio_plot}", flush=True)
    print(f"First derivative plot: {derivative_plot}", flush=True)
    print("", flush=True)
    print("First results:", flush=True)
    for curve in curves[:10]:
        print(f"  Cap.{curve.capillary:02d}: Tm = {curve.tm:.2f} degC", flush=True)
    if show_plots:
        print("", flush=True)
        print("Close the plot window to finish the script.", flush=True)
        plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
