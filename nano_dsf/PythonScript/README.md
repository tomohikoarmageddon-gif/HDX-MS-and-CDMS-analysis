# nanoDSF Melt Curves

Run the reusable script with a Prometheus melt-scan export and a sample map:

```bash
python nano_dsf_meltcurve.py \
  --meltscan path/to/meltscan.csv \
  --sample-map path/to/sample_map.csv \
  --output-dir path/to/results
```

The melt-scan export must contain `Temperature for Cap.N (°C)` and
`Ratio 350 nm / 330 nm for Cap.N` columns for each mapped capillary. The map
requires `Capillary` and `Sample ID` columns. Sample IDs encode concentration
and ion, for example `0mM_control`, `10mM_CaCl2`, and `10mM_MgCl2`.

The code interprets `01mM` as 0.1 mM. Check that this naming convention is
appropriate for your own sample map.

Each capillary is smoothed with a centered moving average (default 10 points),
then min-max normalized over 40-85 C and interpolated onto a common grid.
Replicates are summarized as mean with SD or SEM. Turbidity is not used.
Full-range and 70-80 C zoom plots are saved as PNG, PDF and SVG, alongside
processed tables and a derivative-based exploratory Tm estimate.

Use `--help` for configurable normalization, smoothing and uncertainty options.
The Tm definition is the largest absolute derivative of a smoothed mean curve;
validate it against the definition required for your experiment.
