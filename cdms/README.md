# CDMS Full/Empty Analysis

`AAV_Full vs Empty.py` is the supplied analysis script, with only the original
Windows-specific input CSV path replaced by `data/cdms_spectrum.csv`.
The analytical and plotting statements are otherwise unchanged.

Run from the repository root after installing the shared requirements:

```bash
python "cdms/AAV_Full vs Empty.py"
```

Required CSV columns:

- `Neutral Mass`: neutral mass in Da, not MDa.
- `Intensity`: the associated spectral intensity.

The original filter retains positive intensities and masses above 3,000,000 Da.
A two-Gaussian model is fitted using the original initial parameters. Peak
areas are numerically integrated over the original spectrum's mass range;
the first peak is reported as Empty and the second as Full. The script does
not automatically verify these peak assignments or constrain fit parameters.
Review the initial parameters, fit quality, mass range and assignments for
each experiment before interpreting the ratios.

The resulting PNG is saved next to the input CSV, followed by `plt.show()`.
Raw spectra and generated figures are not tracked in this repository.
