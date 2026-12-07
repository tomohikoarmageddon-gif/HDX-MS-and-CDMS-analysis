# HDX-MS and CDMS Analysis

This repository contains only these five analysis workflows:

| Workflow | Entry points |
| --- | --- |
| General Woods plots | [Notebook](hdx_ms/plot_woods.ipynb), [Python](hdx_ms/plot_woods.py) |
| Sequence-specific PF simulation | [Notebook](hdx_ms/pf_uptake_overlay.ipynb), [Python](hdx_ms/pf_uptake_overlay.py) |
| PDLA-reference PF simulation | [Notebook](hdx_ms/pdla_pf_profiles.ipynb), [Python](hdx_ms/pdla_pf_profiles.py) |
| Bimodal HDX-MS analysis | [Latest 4 C notebook](bimodal/Bimodal_analysis_HDX_Good-4C.ipynb) |
| nanoDSF melt curves | [Notebook](nano_dsf/ForJupyter/nano_dsf_meltcurve_analysis.ipynb), [Python](nano_dsf/PythonScript/nano_dsf_meltcurve.py) |
| CDMS Full/Empty analysis | [AAV_Full vs Empty.py](cdms/AAV_Full%20vs%20Empty.py) |

The two PF entries are one workflow category. Legacy code, the separate general
DSF script, temperature-comparison code, GUI, GraphPad tools, BX processing,
Sublocalization, and unrelated plotting scripts are not part of the current tree.

## Setup

Use Python 3.10 or newer:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

Input data are private and are not included. Edit the input paths in each
notebook or script before running. Notebook outputs and personal absolute
paths have been removed from the publication copies. The original local
research files are unchanged.

## Woods and PF

Start Jupyter from the `hdx_ms` directory so that the notebooks can import their
neighboring Python modules:

```bash
cd hdx_ms
jupyter lab
```

The scripts also have command-line help:

```bash
python hdx_ms/plot_woods.py --help
python hdx_ms/pf_uptake_overlay.py --help
python hdx_ms/pdla_pf_profiles.py --help
```

For normalization and theoretical curves, verify the chosen terminal-residue
exclusions, pH/pD convention, temperature, D2O fraction, and PF values. The PF
model uses [HDXrate](https://github.com/Jhsmit/HDXrate) as a separately installed
dependency; it is not vendored here. The retained PF READMEs document their
workflow-specific settings.

## Bimodal Analysis

Start Jupyter from `bimodal/` and open the latest 4 C notebook. Set
`spec_export_dir` to the local spectrum-export folder. This notebook contains
its own analysis functions; no older notebook or legacy module is required.
Its Gaussian fits and model-selection criteria are specific to the workflow
and are not by themselves proof of an EX1 mechanism.

## nanoDSF

The dedicated nanoDSF implementation reads a Prometheus-style melt-scan CSV and
a capillary/sample map, smooths and normalizes the 350/330 ratio, summarizes
replicates, and generates Ca/Mg curves and an exploratory derivative-based Tm
table. Turbidity is intentionally excluded.

```bash
python nano_dsf/PythonScript/nano_dsf_meltcurve.py \
  --meltscan path/to/meltscan.csv \
  --sample-map path/to/sample_map.csv \
  --output-dir outputs/nano_dsf
```

For Jupyter, start from `nano_dsf/ForJupyter/`. The default inputs are
`nano_dsf/data/meltscan.csv` and `nano_dsf/data/sample_map.csv`; these paths can
be changed in the first code cell. See the nanoDSF subdirectory READMEs for the
required column formats and analysis conventions.

## CDMS

The attached Full/Empty script is retained with its analysis unchanged. Only
the original Windows-specific `datapath` has been replaced by an editable
relative path. Run it from the repository root:

```bash
python "cdms/AAV_Full vs Empty.py"
```

Its default input is `data/cdms_spectrum.csv`, with `Neutral Mass` (Da) and
`Intensity` columns. Review the mass filter, initial Gaussian parameters and
the assignment of the first/second peaks to Empty/Full for your sample. The
plot is written beside the input CSV. See [cdms/README.md](cdms/README.md).

## Tests

```bash
PYTHONPATH=hdx_ms:nano_dsf/PythonScript python -m unittest discover -s tests -v
```

The tests use synthetic data, not experimental files. They do not replace
validation of model choice and settings on the intended experiment.

## Source and License

`source_manifest.json` lists the current files and their SHA-256 hashes.
The repository retains its previous commit history, but superseded workflows
and all legacy directories have been removed from the current branch contents.
No source distribution license has been selected. Third-party packages retain
their own licenses.
