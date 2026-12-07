#!/usr/bin/env python3
"""Ideal EX2 uptake profiles using HDXrate's PDLA ('poly') reference.

This is an internal Ala amide reference-rate model, not a simulation of a
finite racemic polymer's secondary structure or stereochemistry. Existing
uptake scripts and experimental data are not imported or modified.
"""
from __future__ import annotations

import argparse
import csv
import importlib.metadata
import json
import math
import sys
from dataclasses import asdict, dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parent
for directory in (ROOT / ".python_deps", ROOT / ".pf_uptake_deps"):
    if directory.is_dir():
        sys.path.insert(0, str(directory))

import numpy as np

DEFAULT_PFS = (1, 10, 50, 100, 1000, 2500, 5000, 10000)


@dataclass(frozen=True)
class PDLAConfig:
    ph: float = 7.4
    temperature_c: float = 4.0
    d_fraction: float = 0.9
    pf_values: tuple[float, ...] = DEFAULT_PFS
    ph_is_pd: bool = False
    time_min_s: float = 0.01
    time_max_s: float = 100000.0
    points: int = 800

    def validate(self):
        if not math.isfinite(self.ph) or not 0 <= self.ph <= 14:
            raise ValueError("pH/pD must be finite and between 0 and 14.")
        if not math.isfinite(self.temperature_c) or self.temperature_c <= -273.15:
            raise ValueError("Temperature must be finite and above absolute zero.")
        if not math.isfinite(self.d_fraction) or not 0 < self.d_fraction <= 1:
            raise ValueError("d_fraction must be > 0 and <= 1.")
        if not self.pf_values or any(not math.isfinite(v) or v < 1 for v in self.pf_values):
            raise ValueError("Specify finite PF values >= 1.")
        if len(set(self.pf_values)) != len(self.pf_values):
            raise ValueError("PF values must be unique.")
        if not (math.isfinite(self.time_min_s) and math.isfinite(self.time_max_s)
                and 0 < self.time_min_s < self.time_max_s):
            raise ValueError("Require 0 < time_min_s < time_max_s, both finite.")
        if not isinstance(self.points, int) or self.points < 2:
            raise ValueError("points must be an integer >= 2.")


def pdla_intrinsic_rate(config: PDLAConfig) -> float:
    """A central Ala in AAAAA excludes free N/C-terminal corrections."""
    from hdxrate import k_int_from_sequence
    config.validate()
    rates = k_int_from_sequence(
        "AAAAA", temperature=config.temperature_c + 273.15, pH_read=config.ph,
        reference="poly", exchange_type="HD", d_percentage=100 * config.d_fraction,
        ph_correction=not config.ph_is_pd,
    )
    rate = float(rates[2])
    if not math.isfinite(rate) or rate <= 0:
        raise ValueError("HDXrate returned an invalid internal Ala rate.")
    return rate


def uptake_percent(times_s, k_int_per_s: float, pf: float) -> np.ndarray:
    """100% = ideal equilibrium uptake; no experimental normalization."""
    times = np.asarray(times_s, dtype=float)
    if np.any(~np.isfinite(times)) or np.any(times < 0):
        raise ValueError("Times must be finite and nonnegative.")
    if not math.isfinite(k_int_per_s) or k_int_per_s <= 0 or not math.isfinite(pf) or pf < 1:
        raise ValueError("Require k_int > 0 and PF >= 1, both finite.")
    return -100.0 * np.expm1(-k_int_per_s * times / pf)


def write_csv(path: Path, fields, rows):
    with path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def render_profiles(path: Path, times, profiles, config: PDLAConfig):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(3.6, 2.7), layout="constrained")
    colors = ["#222222", "#2864ba", "#008b70", "#d34a43",
              "#b87c00", "#a74388", "#008db3", "#656565"]
    styles = ["-", "--", "-.", ":"]
    positive = times > 0
    for index, (pf, values) in enumerate(profiles.items()):
        ax.plot(times[positive], values[positive], label=f"PF={pf:g}",
                color=colors[index % len(colors)], lw=1.05,
                ls=styles[(index // len(colors)) % len(styles)])
    ax.set_xscale("log")
    ax.set_xlim(config.time_min_s, config.time_max_s)
    ax.set_ylim(0, 105)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.tick_params(axis="both", labelsize=8.5, pad=2)
    ax.set_xlabel("Labeling time (sec)", fontsize=9, labelpad=3)
    ax.set_ylabel("Theoretical uptake (%)", fontsize=9, labelpad=3)
    ph_label = "pD" if config.ph_is_pd else "pH"
    fig.suptitle(f"PDLA reference model\n{ph_label} {config.ph:g} | {config.temperature_c:g} C",
                 fontsize=9, linespacing=1.05)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(which="major", color="#d9d9d9", lw=.4)
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncols=2,
               frameon=False, fontsize=8, handlelength=2, columnspacing=1.2,
               labelspacing=.25, borderpad=.15)
    fig.savefig(path, dpi=600, facecolor="white", bbox_inches=None)
    plt.close(fig)


def run_pdla_profiles(output_dir: Path, config: PDLAConfig = PDLAConfig()) -> Path:
    config.validate()
    k_int = pdla_intrinsic_rate(config)
    report_times = np.array([15., 30., 60., 180., 600., 3600.])
    report_times = report_times[(report_times >= config.time_min_s) & (report_times <= config.time_max_s)]
    times = np.unique(np.r_[0.0, np.geomspace(config.time_min_s, config.time_max_s, config.points), report_times])
    profiles = {pf: uptake_percent(times, k_int, pf) for pf in config.pf_values}
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    wide_rows = [{"Time (sec)": float(t), **{f"PF={pf:g}": float(values[i]) for pf, values in profiles.items()}}
                 for i, t in enumerate(times)]
    write_csv(output / "pdla_pf_profiles_graphpad.csv", ["Time (sec)"] + [f"PF={p:g}" for p in profiles], wide_rows)
    write_csv(output / "pdla_pf_profiles_long.csv", ["pf", "time_s", "uptake_percent", "ideal_d_per_amide"],
              [{"pf": pf, "time_s": float(t), "uptake_percent": float(value),
                "ideal_d_per_amide": float(value / 100 * config.d_fraction)}
               for pf, values in profiles.items() for t, value in zip(times, values)])
    write_csv(output / "pdla_pf_kinetics.csv", ["pf", "k_int_per_s", "k_obs_per_s", "half_time_s"],
              [{"pf": pf, "k_int_per_s": k_int, "k_obs_per_s": k_int / pf,
                "half_time_s": math.log(2) * pf / k_int} for pf in profiles])
    settings = {"config": asdict(config), "hdxrate_version": importlib.metadata.version("hdxrate"),
                "reference": "poly", "rate_probe_sequence": "AAAAA", "rate_probe_position": 3,
                "k_int_per_s": k_int,
                "effective_pD": config.ph if config.ph_is_pd else config.ph + 0.4 * config.d_fraction,
                "model": "uniform PF applied to internal Ala rate: 100*(1-exp(-k_int*t/PF))",
                "normalization": "ideal equilibrium uptake is 100%; no Full-D or observed peak",
                "limitations": "reference-rate model only; no stereochemistry, terminal effects or polymer secondary structure",
                "source": "https://github.com/Jhsmit/HDXrate"}
    (output / "run_settings.json").write_text(json.dumps(settings, indent=2), encoding="utf-8")
    png = output / "pdla_pf_profiles.png"
    render_profiles(png, times, profiles, config)
    return png


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ph", type=float, default=7.4)
    parser.add_argument("--temperature-c", type=float, default=4)
    parser.add_argument("--d-fraction", type=float, default=.9)
    parser.add_argument("--ph-is-pd", action="store_true")
    parser.add_argument("--pf", type=float, nargs="+", default=list(DEFAULT_PFS))
    parser.add_argument("--time-min-s", type=float, default=.01)
    parser.add_argument("--time-max-s", type=float, default=100000)
    parser.add_argument("--points", type=int, default=800)
    parser.add_argument("--output-dir", type=Path, default=Path("pdla_pf_output"))
    args = parser.parse_args()
    config = PDLAConfig(args.ph, args.temperature_c, args.d_fraction, tuple(args.pf), args.ph_is_pd,
                        args.time_min_s, args.time_max_s, args.points)
    try:
        png = run_pdla_profiles(args.output_dir, config)
    except (ImportError, ValueError) as exc:
        parser.exit(2, f"Error: {exc}\n")
    print(f"PNG: {png.resolve()}")
    print(f"GraphPad CSV and kinetics: {png.parent.resolve()}")


if __name__ == "__main__":
    main()
