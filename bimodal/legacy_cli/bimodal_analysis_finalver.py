"""
Bimodal Analysis for HDX-MS Data
=================================
Isotope group extraction, Gaussian fitting (single / bimodal),
and HDX metrics calculation from stick-spectrum CSV files.
"""

import argparse
import os
import re

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit


# ===========================================================================
# Constants
# ===========================================================================

AA_MONO_MASS = {
    "A": 71.037113805,
    "C": 103.009184505,
    "D": 115.026943065,
    "E": 129.042593135,
    "F": 147.068413945,
    "G": 57.021463735,
    "H": 137.058911875,
    "I": 113.084064015,
    "K": 128.094963050,
    "L": 113.084064015,
    "M": 131.040484645,
    "N": 114.042927470,
    "P": 97.052763875,
    "Q": 128.058577540,
    "R": 156.101111050,
    "S": 87.032028435,
    "T": 101.047678505,
    "V": 99.068413945,
    "W": 186.079312980,
    "Y": 163.063328575,
}

MASS_H    = 1.00782503223
MASS_H2O  = 18.010564684
DELTA_ISO = 1.0033548378   # monoisotopic mass difference between isotopes
ISOTOPE_SPACING_TOLERANCE_FRACTION = 0.25
DEFAULT_OUTPUT_DIR = 'data/260519_test'


# ===========================================================================
# Peptide mass utilities
# ===========================================================================

def calc_peptide_mono_mass(sequence: str) -> float:
    """Return neutral monoisotopic mass of a peptide (including H2O)."""
    return MASS_H2O + sum(AA_MONO_MASS[aa] for aa in sequence)


def mono_mz_from_sequence(sequence: str, z: int) -> float:
    """Return monoisotopic m/z for a given peptide and charge state."""
    neutral_mass = calc_peptide_mono_mass(sequence)
    return (neutral_mass + z * MASS_H) / z


def count_exchangeable_residues(sequence: str) -> int:
    """Return the number of exchangeable backbone amides (excludes N-term and Pro)."""
    return len(sequence) - sequence.count("P") - 1


# ===========================================================================
# File / path helpers
# ===========================================================================

def extract_sequence_from_path(csv_file: str) -> str:
    """
    Extract the amino acid sequence embedded in a file path.
    Example: 0101-0131-QERLQEDTSF... -> QERLQEDTSF...
    """
    for part in csv_file.split(os.sep):
        m = re.search(r"([ACDEFGHIKLMNPQRSTVWY]{4,})", part)
        if m:
            return m.group(1)
    raise ValueError(f"Sequence not found in path: {csv_file}")


def parse_csv_filename(filename: str) -> dict | None:
    """
    Parse HDX CSV filenames of the form '<timepoint>-<replicate>-z<charge>.csv'.
    Returns a dict with keys 'timepoint', 'replicate', 'z', or None if no match.
    """
    m = re.match(r"(\d+s)-(\d+)-z(\d+)\.csv", filename)
    if not m:
        return None
    return {
        "timepoint": m.group(1),
        "replicate": int(m.group(2)),
        "z": int(m.group(3)),
    }


def timepoint_to_seconds(tp: str) -> int:
    """Convert a timepoint string such as '30s' to integer seconds."""
    return int(tp.replace("s", ""))


# ===========================================================================
# Isotope group extraction
# ===========================================================================

def extract_isotope_groups(csv_file: str, z: int, tol: float = 0.01, min_peaks: int = 3) -> list:
    """
    Auto-detect isotope groups from a stick-spectrum CSV (no header, columns: m/z, intensity).

    Parameters
    ----------
    csv_file  : path to the CSV file
    z         : charge state
    tol       : tolerance for consecutive isotope spacing (Da)
    min_peaks : minimum peaks required to keep a group

    Returns
    -------
    List of DataFrames, each representing one isotope group.
    """
    df = pd.read_csv(csv_file, header=None, names=["mz", "intensity"])
    df = df.sort_values("mz").reset_index(drop=True)

    delta = 1.003355 / z
    groups, current_group = [], [df.iloc[0]]

    for i in range(1, len(df)):
        mz_diff = df.loc[i, "mz"] - df.loc[i - 1, "mz"]
        if abs(mz_diff - delta) <= tol:
            current_group.append(df.iloc[i])
        else:
            if len(current_group) >= min_peaks:
                groups.append(pd.DataFrame(current_group))
            current_group = [df.iloc[i]]

    if len(current_group) >= min_peaks:
        groups.append(pd.DataFrame(current_group))

    return groups


def extract_isotope_group_from_mono(csv_file: str, sequence: str, z: int, ppm: float = 30) -> pd.DataFrame:
    """
    Extract an isotope group from a stick-spectrum CSV using the theoretical
    monoisotopic m/z as the anchor.

    Parameters
    ----------
    csv_file : path to the CSV file
    sequence : peptide sequence (single-letter codes)
    z        : charge state
    ppm      : mass tolerance in ppm

    Returns
    -------
    DataFrame with columns 'mz' and 'intensity' for the matched isotope peaks.
    """
    df = pd.read_csv(csv_file, header=None, names=["mz", "intensity"])

    mz0 = mono_mz_from_sequence(sequence, z)
    delta = DELTA_ISO / z
    n_isotopes = count_exchangeable_residues(sequence)

    matched = []
    for i in range(n_isotopes):
        target_mz = mz0 + i * delta
        tol = target_mz * ppm * 1e-6
        sub = df[np.abs(df["mz"] - target_mz) <= tol]
        if not sub.empty:
            matched.append(sub.loc[sub["intensity"].idxmax()])

    return pd.DataFrame(matched)


def theoretical_isotope_sticks(sequence: str, z: int, n_isotopes: int = 10) -> np.ndarray:
    """Return an array of theoretical isotope m/z values."""
    mz0 = mono_mz_from_sequence(sequence, z)
    delta = DELTA_ISO / z
    return np.array([mz0 + i * delta for i in range(n_isotopes)])


# ===========================================================================
# Gaussian models and fitting
# ===========================================================================

def gaussian(x, A, mu, sigma):
    """Single Gaussian."""
    return A * np.exp(-(x - mu) ** 2 / (2 * sigma ** 2))


def bimodal_gaussian(x, A1, mu1, sigma1, A2, mu2, sigma2):
    """Sum of two Gaussians."""
    return gaussian(x, A1, mu1, sigma1) + gaussian(x, A2, mu2, sigma2)


def prepare_stick_data(group: pd.DataFrame, normalize: bool = True):
    """Return (x, y) arrays from an isotope-group DataFrame, optionally normalised."""
    x = group["mz"].values
    y = group["intensity"].values
    if normalize:
        y = y / y.max()
    return x, y


def calc_r_squared(y_obs: np.ndarray, y_fit: np.ndarray) -> float:
    """Coefficient of determination (R^2)."""
    ss_res = np.sum((y_obs - y_fit) ** 2)
    ss_tot = np.sum((y_obs - np.mean(y_obs)) ** 2)
    return 1 - ss_res / ss_tot if ss_tot > 0 else np.nan


def fit_uncertainty_from_intensity(y: np.ndarray) -> np.ndarray:
    """Return curve_fit sigma values that give high-intensity points more weight."""
    floor = max(float(np.max(y)) * 1e-3, np.finfo(float).eps)
    return 1 / np.sqrt(np.maximum(y, 0) + floor)


def gaussian_fit_bounds(x: np.ndarray, n_components: int):
    """Return positive-amplitude/positive-width bounds for Gaussian fitting."""
    mz_span = max(float(x.max() - x.min()), np.finfo(float).eps)
    min_sigma = max(mz_span / 500, np.finfo(float).eps)
    max_sigma = mz_span

    if n_components == 1:
        return ([0.0, x.min(), min_sigma], [np.inf, x.max(), max_sigma])

    return (
        [0.0, x.min(), min_sigma, 0.0, x.min(), min_sigma],
        [np.inf, x.max(), max_sigma, np.inf, x.max(), max_sigma],
    )


def fit_single_gaussian(group: pd.DataFrame):
    """Fit a weighted single Gaussian to an isotope group. Returns (A, mu, sigma)."""
    x, y = prepare_stick_data(group)
    sigma0 = max((x.max() - x.min()) / 10, np.finfo(float).eps)
    p0 = [1.0, x[np.argmax(y)], sigma0]
    popt, _ = curve_fit(
        gaussian,
        x,
        y,
        p0=p0,
        bounds=gaussian_fit_bounds(x, n_components=1),
        sigma=fit_uncertainty_from_intensity(y),
        absolute_sigma=False,
        maxfev=10000,
    )
    return popt


def fit_single_gaussian_with_r2(group: pd.DataFrame):
    """Fit a weighted single Gaussian and return (popt, R^2)."""
    x, y = prepare_stick_data(group)
    sigma0 = max((x.max() - x.min()) / 10, np.finfo(float).eps)
    p0 = [1.0, x[np.argmax(y)], sigma0]
    popt, _ = curve_fit(
        gaussian,
        x,
        y,
        p0=p0,
        bounds=gaussian_fit_bounds(x, n_components=1),
        sigma=fit_uncertainty_from_intensity(y),
        absolute_sigma=False,
        maxfev=10000,
    )
    r2 = calc_r_squared(y, gaussian(x, *popt))
    return popt, r2


def initial_guess_bimodal(x: np.ndarray, y: np.ndarray) -> list:
    """Generate an initial parameter guess for a bimodal Gaussian fit."""
    idx = np.argsort(y)[-2:]
    idx = idx[np.argsort(x[idx])]
    mu1, mu2 = x[idx]
    A1, A2 = y[idx]
    sigma = max((x.max() - x.min()) / 20, np.finfo(float).eps)
    return [A1, mu1, sigma, A2, mu2, sigma]


def fit_bimodal_gaussian(group: pd.DataFrame):
    """Fit a weighted bimodal Gaussian. Returns (A1, mu1, s1, A2, mu2, s2)."""
    x, y = prepare_stick_data(group)
    p0 = initial_guess_bimodal(x, y)
    popt, _ = curve_fit(
        bimodal_gaussian,
        x,
        y,
        p0=p0,
        bounds=gaussian_fit_bounds(x, n_components=2),
        sigma=fit_uncertainty_from_intensity(y),
        absolute_sigma=False,
        maxfev=10000,
    )
    return popt


def fit_bimodal_gaussian_with_r2(group: pd.DataFrame):
    """Fit a weighted bimodal Gaussian and return (popt, R^2)."""
    x, y = prepare_stick_data(group)
    p0 = initial_guess_bimodal(x, y)
    popt, _ = curve_fit(
        bimodal_gaussian,
        x,
        y,
        p0=p0,
        bounds=gaussian_fit_bounds(x, n_components=2),
        sigma=fit_uncertainty_from_intensity(y),
        absolute_sigma=False,
        maxfev=10000,
    )
    r2 = calc_r_squared(y, bimodal_gaussian(x, *popt))
    return popt, r2


# ===========================================================================
# HDX metrics
# ===========================================================================

def gaussian_area(A: float, sigma: float) -> float:
    """Analytical area under a Gaussian."""
    return A * sigma * np.sqrt(2 * np.pi)


def calc_weighted_centroid(mz: np.ndarray, intensity: np.ndarray) -> float:
    """Return centroid: sum(m/z * intensity) / sum(intensity)."""
    total_intensity = np.sum(intensity)
    if total_intensity <= 0:
        raise ValueError("Total intensity must be positive to calculate centroid")
    return np.sum(mz * intensity) / total_intensity


def keep_consecutive_isotope_peaks(
    group: pd.DataFrame,
    z: int,
    tolerance_fraction: float = ISOTOPE_SPACING_TOLERANCE_FRACTION,
) -> pd.DataFrame:
    """Return the best consecutive isotope peak series.

    Candidate series are built in m/z order. A series continues only while the
    next peak is close to DELTA_ISO / z. The longest series is kept; ties are
    resolved by the summed observed intensity. This avoids starting from a
    stray low-m/z peak and breaking the fit early.
    """
    if group.empty or len(group) <= 1:
        return group.copy()

    sorted_group = group.sort_values("mz").reset_index(drop=True)
    isotope_spacing = DELTA_ISO / z
    tolerance_mz = isotope_spacing * tolerance_fraction

    runs = []
    current_run = [0]
    for idx in range(1, len(sorted_group)):
        mz_diff = sorted_group.loc[idx, "mz"] - sorted_group.loc[current_run[-1], "mz"]
        if abs(mz_diff - isotope_spacing) <= tolerance_mz:
            current_run.append(idx)
        else:
            runs.append(current_run)
            current_run = [idx]
    runs.append(current_run)

    best_run = max(
        runs,
        key=lambda run: (
            len(run),
            sorted_group.loc[run, "intensity"].sum(),
        ),
    )
    return sorted_group.loc[best_run].reset_index(drop=True)


def calc_intensity_weighted_centroid(group: pd.DataFrame) -> float:
    """Return isotope-stick centroid from observed stick intensities."""
    return calc_weighted_centroid(
        group["mz"].to_numpy(),
        group["intensity"].to_numpy(),
    )


def calc_gaussian_component_centroid(x: np.ndarray, A: float, mu: float, sigma: float) -> float:
    """Return centroid using fitted Gaussian intensities at isotope-stick m/z values."""
    y_component = gaussian(x, A, mu, sigma)
    return calc_weighted_centroid(x, y_component)


def extract_hdx_metrics_from_non_d(popt_bimodal, group: pd.DataFrame, non_d_centroid: float, z: int) -> dict:
    """
    Compute HDX metrics relative to the Non-D centroid.

    D_low and D_high use isotope-stick centroids calculated from the fitted
    Gaussian component intensities at each observed isotope m/z.

    Returns a dict with keys:
        population_low, population_high, D_low, D_high, D_mean
    """
    A1, mu1, s1, A2, mu2, s2 = popt_bimodal

    area1 = gaussian_area(A1, s1)
    area2 = gaussian_area(A2, s2)
    total = area1 + area2

    p1 = area1 / total
    p2 = area2 / total

    x = group["mz"].to_numpy()
    centroid1 = calc_gaussian_component_centroid(x, A1, mu1, s1)
    centroid2 = calc_gaussian_component_centroid(x, A2, mu2, s2)

    if centroid1 <= centroid2:
        low_centroid, high_centroid = centroid1, centroid2
        p_low, p_high = p1, p2
    else:
        low_centroid, high_centroid = centroid2, centroid1
        p_low, p_high = p2, p1

    D_low  = (low_centroid - non_d_centroid) * z
    D_high = (high_centroid - non_d_centroid) * z
    D_mean = p_low * D_low + p_high * D_high

    return {
        "population_low":  p_low,
        "population_high": p_high,
        "D_low":   D_low,
        "D_high":  D_high,
        "D_mean":  D_mean,
    }


def compute_non_d_centroids(spec_export_dir: str, ppm: float = 30) -> dict:
    """
    Walk spec_export_dir, find all Non-D CSV files, calculate isotope-stick
    centroids, and return a mapping (protein_state, sequence, z) -> centroid.
    """
    non_d_map = {}

    for state in os.listdir(spec_export_dir):
        state_path = os.path.join(spec_export_dir, state)
        if not os.path.isdir(state_path):
            continue

        for seq_dir in os.listdir(state_path):
            seq_path = os.path.join(state_path, seq_dir)
            if not os.path.isdir(seq_path):
                continue

            sequence = extract_sequence_from_path(seq_path)

            for fname in os.listdir(seq_path):
                if not fname.startswith("Non-D"):
                    continue
                m = re.match(r"Non-D-(\d+)-z(\d+)\.csv", fname)
                if not m:
                    continue

                z = int(m.group(2))
                csv_file = os.path.join(seq_path, fname)

                group = extract_isotope_group_from_mono(csv_file, sequence, z, ppm=ppm)
                group = keep_consecutive_isotope_peaks(group, z)
                non_d_map[(state, sequence, z)] = calc_intensity_weighted_centroid(group)

    return non_d_map


# ===========================================================================
# CSV collection and batch analysis
# ===========================================================================

def collect_csv_files(spec_export_dir: str) -> pd.DataFrame:
    """
    Walk spec_export_dir and return a DataFrame of all HDX CSV files
    (Non-D files excluded) with columns:
        protein_state, sequence, csv_file, timepoint, replicate, z
    """
    records = []

    for state in os.listdir(spec_export_dir):
        state_path = os.path.join(spec_export_dir, state)
        if not os.path.isdir(state_path):
            continue

        for seq_dir in os.listdir(state_path):
            seq_path = os.path.join(state_path, seq_dir)
            if not os.path.isdir(seq_path):
                continue

            sequence = extract_sequence_from_path(seq_path)

            for fname in os.listdir(seq_path):
                if fname.startswith("Non-D") or not fname.endswith(".csv"):
                    continue
                info = parse_csv_filename(fname)
                if info is None:
                    continue

                records.append({
                    "protein_state": state,
                    "sequence": sequence,
                    "csv_file": os.path.join(seq_path, fname),
                    **info,
                })

    return pd.DataFrame(records)


def analyze_all(spec_export_dir: str, ppm: float = 30) -> pd.DataFrame:
    """
    Run bimodal Gaussian fitting on every HDX timepoint CSV and return
    a DataFrame with HDX metrics per row.
    """
    table    = collect_csv_files(spec_export_dir)
    non_d_map = compute_non_d_centroids(spec_export_dir, ppm=ppm)
    results  = []

    for _, row in table.iterrows():
        key = (row["protein_state"], row["sequence"], row["z"])
        if key not in non_d_map:
            continue

        non_d_centroid = non_d_map[key]

        try:
            group = extract_isotope_group_from_mono(
                row["csv_file"], row["sequence"], row["z"], ppm=ppm
            )
            group = keep_consecutive_isotope_peaks(group, row["z"])
            if len(group) < 5:
                continue

            popt, r2 = fit_bimodal_gaussian_with_r2(group)
            metrics   = extract_hdx_metrics_from_non_d(popt, group, non_d_centroid, row["z"])

            results.append({**row, **metrics, "R2": r2})

        except Exception as e:
            print(f"Failed: {row['csv_file']} - {e}")

    return pd.DataFrame(results)


# ===========================================================================
# Plotting helpers
# ===========================================================================

def plot_isotope_stick(csv_file: str, z: int, mz_min=None, mz_max=None, normalize: bool = True):
    """Plot a stick spectrum from a CSV file."""
    df = pd.read_csv(csv_file, header=None, names=["mz", "intensity"])
    if mz_min is not None:
        df = df[df["mz"] >= mz_min]
    if mz_max is not None:
        df = df[df["mz"] <= mz_max]
    if normalize:
        df["intensity"] = df["intensity"] / df["intensity"].max()

    plt.figure(figsize=(8, 4))
    for mz, inten in zip(df["mz"], df["intensity"]):
        plt.vlines(mz, 0, inten, linewidth=1)

    delta_mz = 1.003355 / z
    plt.title(f"Isotopic stick distribution (z={z}, delta m/z approx {delta_mz:.4f})")
    plt.xlabel("m/z")
    plt.ylabel("Normalized Intensity" if normalize else "Intensity")
    plt.tight_layout()
    plt.show()


def plot_isotope_groups(groups: list, z: int, sequence: str, normalize: bool = True):
    """Plot multiple isotope groups together."""
    plt.figure(figsize=(9, 4))

    for g in groups:
        inten = g["intensity"]
        if normalize:
            inten = inten / inten.max()
        for mz, it in zip(g["mz"], inten):
            plt.vlines(mz, 0, it, linewidth=1)

    mz0  = mono_mz_from_sequence(sequence, z)
    xmax = mz0 + len(sequence) / z
    plt.xlim(mz0 - 0.2, xmax)
    plt.xlabel("m/z")
    plt.ylabel("Normalized Intensity" if normalize else "Intensity")
    plt.title(f"Isotope sticks (z={z}, residues={len(sequence)})")
    plt.tight_layout()
    plt.show()


def plot_panel(ax, csv_file: str, sequence: str, z: int, is_non_d: bool, label=None):
    """Draw one panel (stick + fit) into an existing Axes object."""
    group = extract_isotope_group_from_mono(csv_file, sequence, z, ppm=30)
    x, y  = prepare_stick_data(group)

    for mz, it in zip(x, y):
        ax.vlines(mz, 0, it, color="black", linewidth=1)

    xfit = np.linspace(x.min(), x.max(), 1000)

    if is_non_d:
        A, mu, sigma = fit_single_gaussian(group)
        ax.plot(xfit, gaussian(xfit, A, mu, sigma), "--", linewidth=2)
    else:
        popt = fit_bimodal_gaussian(group)
        ax.plot(xfit, bimodal_gaussian(xfit, *popt), "--")
        ax.plot(xfit, gaussian(xfit, popt[0], popt[1], popt[2]), ":")
        ax.plot(xfit, gaussian(xfit, popt[3], popt[4], popt[5]), ":")

    mz0 = mono_mz_from_sequence(sequence, z)
    ax.set_xlim(mz0 - 0.2, mz0 + len(sequence) / z)
    ax.set_ylim(0, 1.05)
    ax.set_yticks([])
    if label is not None:
        ax.set_ylabel(label)


def plot_hdx_timecourse(summary_df: pd.DataFrame, protein_state: str, save_path: str | None = None):
    """
    Plot D_low and D_high over time (log scale) for one protein state,
    with error bars from replicates.
    """
    sub = summary_df[summary_df["protein_state"] == protein_state]

    plt.figure(figsize=(5, 4))
    plt.errorbar(sub["time_s"], sub["D_low_mean"],  yerr=sub["D_low_sd"],
                 fmt="o-",  capsize=3, label="Low population")
    plt.errorbar(sub["time_s"], sub["D_high_mean"], yerr=sub["D_high_sd"],
                 fmt="s--", capsize=3, label="High population")
    plt.xscale("log")
    plt.xlabel("Time (s)")
    plt.ylabel("Deuterium uptake (D)")
    plt.title(protein_state)
    plt.legend()
    plt.tight_layout()
    if save_path is not None:
        plt.savefig(save_path, bbox_inches="tight")
        plt.close()
    else:
        plt.show()


def plot_hdx_grid_with_non_d(
    spec_export_dir: str,
    protein_states: list,
    replicate: int = 1,
    save_path: str | None = None,
):
    """
    Plot a grid of panels (Non-D + all timepoints x protein states).
    """
    records = collect_csv_files(spec_export_dir)
    records = records[records["replicate"] == replicate].copy()
    records["time_s"] = records["timepoint"].apply(timepoint_to_seconds)

    timepoints = (
        records[["timepoint", "time_s"]]
        .drop_duplicates()
        .sort_values("time_s")["timepoint"]
        .tolist()
    )

    n_rows = len(timepoints) + 1   # +1 for Non-D row
    n_cols = len(protein_states)

    plt.close("all")
    fig, axes = plt.subplots(
        n_rows, n_cols,
        figsize=(5 * n_cols, 1.2 * n_rows),
        sharex=True,
        gridspec_kw={"width_ratios": [0.9] + [1] * (n_cols - 1)},
        constrained_layout=True,
        dpi=300,
    )
    if n_cols == 1:
        axes = axes[:, np.newaxis]

    for col, state in enumerate(protein_states):
        df_state = records[records["protein_state"] == state]

        # Find Non-D CSV
        non_d_csv = None
        for root, _, files in os.walk(os.path.join(spec_export_dir, state)):
            for f in files:
                if f.startswith("Non-D") and f.endswith(".csv"):
                    non_d_csv = os.path.join(root, f)
                    break

        if non_d_csv is None:
            raise ValueError(f"Non-D CSV not found for state: {state}")

        ref      = df_state.iloc[0]
        sequence = ref["sequence"]
        z        = ref["z"]

        # Non-D panel (top row)
        plot_panel(axes[0, col], non_d_csv, sequence, z,
                   is_non_d=True, label="Non-D" if col == 0 else None)
        axes[0, col].set_title(state)

        # HDX timepoint panels
        for row_idx, tp in enumerate(timepoints, start=1):
            sub = df_state[df_state["timepoint"] == tp]
            ax  = axes[row_idx, col]
            if sub.empty:
                ax.axis("off")
                continue
            r = sub.iloc[0]
            plot_panel(ax, r["csv_file"], sequence, z,
                       is_non_d=False, label=tp if col == 0 else None)

    for col in range(n_cols):
        axes[-1, col].set_xlabel("m/z")

    plt.tight_layout()
    if save_path is not None:
        plt.savefig(save_path, bbox_inches="tight")
        plt.close()
    else:
        plt.show()


# ===========================================================================
# Matplotlib style settings (publication quality)
# ===========================================================================

def apply_publication_style():
    mpl.rcParams.update({
        "font.family":        "Arial",
        "font.size":          10,
        "figure.dpi":         300,
        "savefig.dpi":        300,
        "axes.linewidth":     1.2,
        "xtick.major.width":  1.2,
        "ytick.major.width":  1.2,
        "lines.linewidth":    2.0,
    })


# ===========================================================================
# Command-line interface
# ===========================================================================

def infer_protein_states(spec_export_dir: str) -> list[str]:
    """Infer protein-state names from immediate subdirectories."""
    return sorted(
        name for name in os.listdir(spec_export_dir)
        if os.path.isdir(os.path.join(spec_export_dir, name))
        and not name.startswith(".")
    )


def safe_filename(name: str) -> str:
    """Return a filesystem-safe filename fragment."""
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", name).strip("_") or "plot"


def parse_args():
    parser = argparse.ArgumentParser(
        description="Run bimodal HDX-MS analysis from a SpecExport directory."
    )
    parser.add_argument(
        "spec_export_dir",
        help="Path to the SpecExport directory containing protein-state folders.",
    )
    parser.add_argument(
        "--ppm",
        type=float,
        default=30,
        help="Mass tolerance in ppm for isotope extraction. Default: 30",
    )
    parser.add_argument(
        "--protein-states",
        nargs="+",
        default=None,
        help="Protein states to plot. Default: infer from subdirectories.",
    )
    parser.add_argument(
        "--replicate",
        type=int,
        default=1,
        help="Replicate number used for the grid plot. Default: 1",
    )
    parser.add_argument(
        "--output-dir",
        default=DEFAULT_OUTPUT_DIR,
        help=f"Directory for saved CSV files and plot images. Default: {DEFAULT_OUTPUT_DIR}",
    )
    parser.add_argument(
        "--no-plots",
        action="store_true",
        help="Print result tables only; do not show matplotlib plots.",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    spec_export_dir = os.path.abspath(args.spec_export_dir)

    if not os.path.isdir(spec_export_dir):
        raise NotADirectoryError(f"SpecExport directory not found: {spec_export_dir}")

    protein_states = args.protein_states or infer_protein_states(spec_export_dir)
    if not protein_states:
        raise ValueError(f"No protein-state directories found in: {spec_export_dir}")

    output_dir = os.path.abspath(args.output_dir)
    os.makedirs(output_dir, exist_ok=True)

    apply_publication_style()

    # --- Batch analysis ---
    df_results = analyze_all(spec_export_dir, ppm=args.ppm)
    print("\n=== HDX results ===")
    print(df_results)

    results_csv = os.path.join(output_dir, "hdx_results.csv")
    df_results.to_csv(results_csv, index=False)
    print(f"Saved CSV: {results_csv}")

    if df_results.empty:
        print("\nNo HDX results were generated.")
        return df_results, pd.DataFrame()

    # --- Summary statistics across replicates ---
    df = df_results[df_results["timepoint"] != "Non-D"].copy()
    df["time_s"] = df["timepoint"].apply(timepoint_to_seconds)

    summary = (
        df.groupby(["protein_state", "time_s"])
        .agg(
            D_low_mean=("D_low",  "mean"),
            D_low_sd  =("D_low",  "std"),
            D_high_mean=("D_high", "mean"),
            D_high_sd  =("D_high", "std"),
            n=("D_low", "count"),
        )
        .reset_index()
    )
    print("\n=== Summary ===")
    print(summary)

    summary_csv = os.path.join(output_dir, "hdx_summary.csv")
    summary.to_csv(summary_csv, index=False)
    print(f"Saved CSV: {summary_csv}")

    if not args.no_plots:
        # --- Time-course plots ---
        for state in protein_states:
            save_path = os.path.join(output_dir, f"timecourse_{safe_filename(state)}.png")
            plot_hdx_timecourse(summary, state, save_path=save_path)
            print(f"Saved plot: {save_path}")

        # --- Grid plot ---
        grid_path = os.path.join(output_dir, f"hdx_grid_replicate{args.replicate}.png")
        plot_hdx_grid_with_non_d(
            spec_export_dir,
            protein_states,
            replicate=args.replicate,
            save_path=grid_path,
        )
        print(f"Saved plot: {grid_path}")

    return df_results, summary


# ===========================================================================
# Main
# ===========================================================================

if __name__ == "__main__":
    main()
