#!/usr/bin/env python3
"""Publication-style nanoDSF melt-curve analysis.

The script reads a Prometheus-style melt-scan CSV and a capillary-to-sample
mapping CSV. Turbidity columns are intentionally ignored. Replicates are
interpolated to a shared temperature grid, then shown as a mean curve with a
subtle mean +/- SD band.
"""

from __future__ import annotations

import argparse
import re
from dataclasses import dataclass
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.signal import savgol_filter


@dataclass(frozen=True)
class AnalysisConfig:
    grid_step_c: float = 0.05
    normalize_min_c: float = 40.0
    normalize_max_c: float = 85.0
    moving_average_points: int = 10
    uncertainty: str = "sd"
    band_alpha: float = 0.10
    line_width: float = 1.2
    tm_smoothing_window_c: float = 1.5
    tm_polyorder: int = 3
    figure_width_in: float = 7.2
    figure_height_in: float = 3.35
    dpi: int = 600


def _clean_columns(frame: pd.DataFrame) -> pd.DataFrame:
    out = frame.copy()
    out.columns = [str(c).replace("\ufeff", "").strip() for c in out.columns]
    return out


def read_sample_map(path: Path) -> pd.DataFrame:
    """Read and validate the capillary-to-sample mapping."""
    mapping = _clean_columns(pd.read_csv(path, encoding="utf-8-sig"))
    required = {"Capillary", "Sample ID"}
    missing = required.difference(mapping.columns)
    if missing:
        raise ValueError(f"Sample map is missing columns: {sorted(missing)}")
    mapping = mapping.loc[:, ["Capillary", "Sample ID"]].copy()
    mapping = mapping.rename(columns={"Capillary": "capillary", "Sample ID": "sample_id"})
    mapping["capillary"] = pd.to_numeric(mapping["capillary"], errors="raise").astype(int)
    mapping["sample_id"] = mapping["sample_id"].astype(str).str.strip()
    if mapping["capillary"].duplicated().any():
        duplicate = mapping.loc[mapping["capillary"].duplicated(), "capillary"].tolist()
        raise ValueError(f"Duplicate capillary IDs in sample map: {duplicate}")
    if (mapping["sample_id"] == "").any():
        raise ValueError("Sample map contains an empty Sample ID")
    parsed = mapping["sample_id"].apply(parse_sample_id).apply(pd.Series)
    return pd.concat([mapping, parsed], axis=1)


def parse_sample_id(sample_id: str) -> dict[str, object]:
    """Extract ion and concentration from labels such as 50mM_CaCl2.

    A compact value such as ``01mM`` is interpreted as 0.1 mM when a decimal
    point is absent. This convention matches the supplied map, which also has
    a distinct 1 mM condition.
    """
    concentration_match = re.search(r"(?:^|_)(\d+(?:[p\.]\d+)?)\s*mM(?:_|$)", sample_id, re.I)
    if concentration_match:
        token = concentration_match.group(1).lower().replace("p", ".")
        if "." not in token and len(token) > 1 and token.startswith("0"):
            concentration = float(f"0.{token[1:]}")
        else:
            concentration = float(token)
    elif re.search(r"(?:^|_)0(?:_|$)", sample_id, re.I):
        # Some exports use a terminal '_0' for the no-salt control.
        concentration = 0.0
    else:
        raise ValueError(f"Could not parse concentration from Sample ID: {sample_id!r}")

    lower = sample_id.lower()
    if "cacl2" in lower or re.search(r"(?:^|_)ca(?:_|$)", lower):
        ion = "Ca"
    elif "mgcl2" in lower or re.search(r"(?:^|_)mg(?:_|$)", lower):
        ion = "Mg"
    elif concentration == 0:
        ion = "Control"
    else:
        ion = "Other"
    condition = "0 mM" if concentration == 0 else f"{concentration:g} mM {ion}Cl$_2$"
    return {"ion": ion, "concentration_mM": concentration, "condition": condition}


def read_meltscan(path: Path, mapping: pd.DataFrame) -> pd.DataFrame:
    """Read only temperature and 350/330-ratio columns; ignore turbidity."""
    raw = _clean_columns(pd.read_csv(path, encoding="utf-8-sig"))
    records: list[pd.DataFrame] = []
    for row in mapping.itertuples(index=False):
        capillary = int(row.capillary)
        temp_pattern = re.compile(rf"^Temperature for Cap\.{capillary} \(°C\)$", re.I)
        ratio_pattern = re.compile(rf"^Ratio 350 nm / 330 nm for Cap\.{capillary}$", re.I)
        temp_candidates = [c for c in raw.columns if temp_pattern.match(c)]
        ratio_candidates = [c for c in raw.columns if ratio_pattern.match(c)]
        if not temp_candidates or not ratio_candidates:
            raise ValueError(
                f"Missing temperature or ratio column for capillary {capillary}. "
                "Check that the melt-scan and sample-map files belong together."
            )
        # Duplicate temperature headers are renamed by pandas (e.g. '.1'); the
        # first temperature column belongs to the fluorescence ratio.
        values = pd.DataFrame(
            {
                "temperature_c": pd.to_numeric(raw[temp_candidates[0]], errors="coerce"),
                "ratio_350_330": pd.to_numeric(raw[ratio_candidates[0]], errors="coerce"),
            }
        ).dropna()
        values = values.sort_values("temperature_c").drop_duplicates("temperature_c")
        values["capillary"] = capillary
        values["sample_id"] = row.sample_id
        values["ion"] = row.ion
        values["concentration_mM"] = float(row.concentration_mM)
        values["condition"] = row.condition
        records.append(values)
    if not records:
        raise ValueError("No capillary data were found")
    return pd.concat(records, ignore_index=True)


def summarize_replicates(long_data: pd.DataFrame, config: AnalysisConfig) -> pd.DataFrame:
    """Smooth, normalize each replicate in 40–85 °C, then summarize N replicates."""
    output: list[pd.DataFrame] = []
    group_cols = ["sample_id", "ion", "concentration_mM", "condition"]
    for keys, group in long_data.groupby(group_cols, sort=False):
        curves = []
        smoothed_curves = []
        raw_curves = []
        mins, maxs = [], []
        for _, cap in group.groupby("capillary"):
            mins.append(max(cap["temperature_c"].min(), config.normalize_min_c))
            maxs.append(min(cap["temperature_c"].max(), config.normalize_max_c))
        low, high = max(mins), min(maxs)
        if high <= low:
            raise ValueError(f"Replicates do not share a temperature range: {keys[0]}")
        grid = np.arange(np.ceil(low / config.grid_step_c) * config.grid_step_c,
                         high + config.grid_step_c / 2, config.grid_step_c)
        capillary_ids = []
        for capillary, cap in group.groupby("capillary"):
            cap = cap.sort_values("temperature_c").copy()
            smoothed_ratio = cap["ratio_350_330"].rolling(
                window=config.moving_average_points,
                center=True,
                min_periods=1,
            ).mean()
            raw_curve = np.interp(grid, cap["temperature_c"], cap["ratio_350_330"])
            smoothed_curve = np.interp(grid, cap["temperature_c"], smoothed_ratio)
            curve_min = float(np.nanmin(smoothed_curve))
            curve_max = float(np.nanmax(smoothed_curve))
            if not np.isfinite(curve_min) or not np.isfinite(curve_max) or curve_max <= curve_min:
                raise ValueError(f"Cannot normalize flat/invalid curve: capillary {capillary}")
            raw_curves.append(raw_curve)
            smoothed_curves.append(smoothed_curve)
            curves.append((smoothed_curve - curve_min) / (curve_max - curve_min))
            capillary_ids.append(str(int(capillary)))
        matrix = np.vstack(curves)
        smoothed_matrix = np.vstack(smoothed_curves)
        raw_matrix = np.vstack(raw_curves)
        n = matrix.shape[0]
        sd = np.std(matrix, axis=0, ddof=1) if n > 1 else np.full(grid.shape, np.nan)
        frame = pd.DataFrame(
            {
                "temperature_c": grid,
                "mean_normalized_ratio": np.mean(matrix, axis=0),
                "sd_normalized_ratio": sd,
                "sem_normalized_ratio": sd / np.sqrt(n),
                "mean_ratio_350_330_smoothed": np.mean(smoothed_matrix, axis=0),
                "sd_ratio_350_330_smoothed": (
                    np.std(smoothed_matrix, axis=0, ddof=1) if n > 1 else np.full(grid.shape, np.nan)
                ),
                "mean_ratio_350_330_raw": np.mean(raw_matrix, axis=0),
                "sd_ratio_350_330_raw": (
                    np.std(raw_matrix, axis=0, ddof=1) if n > 1 else np.full(grid.shape, np.nan)
                ),
                "n": n,
                "capillaries": ";".join(capillary_ids),
            }
        )
        for column, value in zip(group_cols, keys):
            frame[column] = value
        output.append(frame)
    return pd.concat(output, ignore_index=True)


def estimate_tm(summary: pd.DataFrame, config: AnalysisConfig) -> pd.DataFrame:
    """Estimate Tm as the strongest absolute slope of a smoothed mean curve."""
    rows = []
    group_cols = ["sample_id", "ion", "concentration_mM", "condition", "n", "capillaries"]
    for keys, group in summary.groupby(group_cols, sort=False):
        group = group.sort_values("temperature_c")
        x = group["temperature_c"].to_numpy()
        y = group["mean_normalized_ratio"].to_numpy()
        step = float(np.median(np.diff(x)))
        window = max(config.tm_polyorder + 2, int(round(config.tm_smoothing_window_c / step)))
        if window % 2 == 0:
            window += 1
        if window >= len(y):
            window = len(y) - 1 if len(y) % 2 == 0 else len(y)
        if window <= config.tm_polyorder:
            tm = np.nan
        else:
            smooth = savgol_filter(y, window_length=window, polyorder=config.tm_polyorder)
            derivative = np.gradient(smooth, x)
            tm = float(x[np.nanargmax(np.abs(derivative))])
        rows.append(dict(zip(group_cols, keys)) | {"tm_c_abs_derivative": tm})
    return pd.DataFrame(rows).sort_values(["ion", "concentration_mM"], ignore_index=True)


def _condition_colors(summary: pd.DataFrame) -> dict[tuple[str, float], object]:
    colors: dict[tuple[str, float], object] = {("Control", 0.0): "#3F3F3F"}
    for ion, cmap_name in (("Ca", "Reds"), ("Mg", "Greens")):
        concentrations = sorted(summary.loc[summary["ion"] == ion, "concentration_mM"].unique())
        if not concentrations:
            continue
        cmap = mpl.colormaps[cmap_name]
        shade_positions = np.linspace(0.38, 0.88, len(concentrations))
        colors.update({(ion, float(c)): cmap(p) for c, p in zip(concentrations, shade_positions)})
    return colors


def configure_publication_style() -> None:
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 8,
            "axes.labelsize": 9,
            "axes.titlesize": 9,
            "legend.fontsize": 7,
            "axes.linewidth": 0.8,
            "xtick.major.width": 0.8,
            "ytick.major.width": 0.8,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )


def plot_melt_curves(summary: pd.DataFrame, output_dir: Path, stem: str,
                     config: AnalysisConfig,
                     x_limits: tuple[float, float] | None = None) -> list[Path]:
    """Create Ca and Mg panels and save PNG, PDF and SVG versions."""
    configure_publication_style()
    colors = _condition_colors(summary)
    fig, axes = plt.subplots(1, 2, figsize=(config.figure_width_in, config.figure_height_in),
                             sharex=True, sharey=True)
    control = summary.loc[summary["ion"] == "Control"]
    band_col = "sd_normalized_ratio" if config.uncertainty == "sd" else "sem_normalized_ratio"

    for ax, ion in zip(axes, ("Ca", "Mg")):
        panel = pd.concat([control, summary.loc[summary["ion"] == ion]], ignore_index=True)
        order = sorted(panel["concentration_mM"].unique())
        for concentration in order:
            curve = panel.loc[panel["concentration_mM"] == concentration].sort_values("temperature_c")
            if curve.empty:
                continue
            curve_ion = str(curve["ion"].iloc[0])
            color = colors[(curve_ion, float(concentration))]
            label = "0 mM" if concentration == 0 else f"{concentration:g} mM"
            x = curve["temperature_c"].to_numpy()
            mean = curve["mean_normalized_ratio"].to_numpy()
            band = curve[band_col].to_numpy()
            ax.fill_between(x, mean - band, mean + band, color=color,
                            alpha=config.band_alpha, linewidth=0, zorder=1)
            ax.plot(x, mean, color=color, linewidth=config.line_width,
                    label=label, zorder=2)
        ax.set_title(f"{ion}Cl$_2$")
        ax.set_xlabel("Temperature (°C)")
        ax.set_xlim(*(x_limits or (config.normalize_min_c, config.normalize_max_c)))
        ax.set_ylim(-0.06, 1.06)
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(title="Concentration", frameon=False, ncol=1, handlelength=2.2)
    axes[0].set_ylabel("Normalized fluorescence ratio")
    fig.tight_layout(w_pad=1.7)

    output_dir.mkdir(parents=True, exist_ok=True)
    paths = []
    for extension in ("png", "pdf", "svg"):
        path = output_dir / f"{stem}.{extension}"
        kwargs = {"dpi": config.dpi} if extension == "png" else {}
        fig.savefig(path, bbox_inches="tight", transparent=False, **kwargs)
        paths.append(path)
    plt.close(fig)
    return paths


def run_analysis(meltscan_csv: Path, sample_map_csv: Path, output_dir: Path,
                 config: AnalysisConfig | None = None) -> dict[str, Path | list[Path]]:
    """Run the complete analysis and return all generated file paths."""
    config = config or AnalysisConfig()
    output_dir.mkdir(parents=True, exist_ok=True)
    mapping = read_sample_map(sample_map_csv)
    long_data = read_meltscan(meltscan_csv, mapping)
    summary = summarize_replicates(long_data, config)
    tm_summary = estimate_tm(summary, config)

    long_path = output_dir / "capillary_ratio_long.csv"
    mean_path = output_dir / "melt_curve_mean_sd.csv"
    tm_path = output_dir / "condition_summary_tm.csv"
    long_data.to_csv(long_path, index=False)
    summary.to_csv(mean_path, index=False)
    tm_summary.to_csv(tm_path, index=False)
    figure_paths = plot_melt_curves(
        summary, output_dir, "melt_curves_Ca_Mg_full_40_85C", config
    )
    figure_paths += plot_melt_curves(
        summary, output_dir, "melt_curves_Ca_Mg_zoom_70_80C", config,
        x_limits=(70.0, 80.0),
    )
    return {"long_data": long_path, "mean_curves": mean_path, "tm_summary": tm_path,
            "figures": figure_paths}


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--meltscan", type=Path, required=True, help="Prometheus melt-scan CSV")
    parser.add_argument("--sample-map", type=Path, required=True, help="Capillary/Sample ID CSV")
    parser.add_argument("--output-dir", type=Path, default=Path("nano_dsf_results"))
    parser.add_argument("--uncertainty", choices=("sd", "sem"), default="sd",
                        help="Shaded band around the mean (default: sd)")
    parser.add_argument("--band-alpha", type=float, default=0.10,
                        help="Opacity of the shaded band (default: 0.10)")
    parser.add_argument("--grid-step", type=float, default=0.05,
                        help="Common interpolation grid in °C (default: 0.05)")
    parser.add_argument("--normalize-min", type=float, default=40.0,
                        help="Lower temperature for min-max normalization (default: 40)")
    parser.add_argument("--normalize-max", type=float, default=85.0,
                        help="Upper temperature for min-max normalization (default: 85)")
    parser.add_argument("--moving-average", type=int, default=10,
                        help="Centered moving-average window in points (default: 10)")
    return parser


def main() -> None:
    args = build_parser().parse_args()
    if not 0 <= args.band_alpha <= 1:
        raise ValueError("--band-alpha must be between 0 and 1")
    if args.grid_step <= 0:
        raise ValueError("--grid-step must be positive")
    if args.normalize_max <= args.normalize_min:
        raise ValueError("--normalize-max must be greater than --normalize-min")
    if args.moving_average < 1:
        raise ValueError("--moving-average must be at least 1")
    config = AnalysisConfig(grid_step_c=args.grid_step, uncertainty=args.uncertainty,
                            band_alpha=args.band_alpha,
                            normalize_min_c=args.normalize_min,
                            normalize_max_c=args.normalize_max,
                            moving_average_points=args.moving_average)
    outputs = run_analysis(args.meltscan, args.sample_map, args.output_dir, config)
    print("Analysis complete")
    for key, value in outputs.items():
        if isinstance(value, list):
            for path in value:
                print(f"  {key}: {path}")
        else:
            print(f"  {key}: {value}")


if __name__ == "__main__":
    main()
