# HDX-MS and CDMS Analysis

Python scripts and Jupyter notebooks for HDX-MS analysis and related assays.
This initial upload contains the available HDX-MS code and a DSF script.
No CDMS-specific implementation is included in this snapshot.

## Setup

Python 3.10 or newer is recommended. Create a virtual environment and install
the dependencies:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

Tkinter is also required for the desktop GUI. Install the Tk-enabled Python
package appropriate for your operating system if it is not already available.

## Main Entry Points

| Analysis | Notebook | Python script |
| --- | --- | --- |
| General Woods plots | [plot_woods.ipynb](hdx_ms/plot_woods.ipynb) | [plot_woods.py](hdx_ms/plot_woods.py) |
| Woods and volcano plots | [plot_woods_volcano.ipynb](hdx_ms/plot_woods_volcano.ipynb) | [plot_woods_volcano.py](hdx_ms/plot_woods_volcano.py) |
| Sequence-specific PF uptake simulation | [pf_uptake_overlay.ipynb](hdx_ms/pf_uptake_overlay.ipynb) | [pf_uptake_overlay.py](hdx_ms/pf_uptake_overlay.py) |
| PDLA-reference PF simulation | [pdla_pf_profiles.ipynb](hdx_ms/pdla_pf_profiles.ipynb) | [pdla_pf_profiles.py](hdx_ms/pdla_pf_profiles.py) |
| Latest 4 C bimodal analysis | [Bimodal_analysis_HDX_Good-4C.ipynb](bimodal/Bimodal_analysis_HDX_Good-4C.ipynb) | Self-contained notebook |
| Other bimodal analysis | [Bimodal_analysis_HDX_Good.ipynb](bimodal/Bimodal_analysis_HDX_Good.ipynb) | Self-contained notebook |
| Uptake plots | [hdx_uptake_plots.ipynb](hdx_ms/hdx_uptake_plots.ipynb) | [hdx_uptake_plots.py](hdx_ms/hdx_uptake_plots.py) |
| GraphPad peptide uptake (Da) | [peptide_uptake_graphpad_da.ipynb](hdx_ms/peptide_uptake_graphpad_da.ipynb) | [peptide_uptake_graphpad_da.py](hdx_ms/peptide_uptake_graphpad_da.py) |
| GraphPad theoretical maxD percent | [peptide_uptake_graphpad_theoretical_maxd.ipynb](hdx_ms/peptide_uptake_graphpad_theoretical_maxd.ipynb) | Supported by peptide_uptake_graphpad_da.py |
| Sublocalization | [aav8_sublocalization_uptake.ipynb](hdx_ms/aav8_sublocalization_uptake.ipynb) | [aav8_sublocalization_uptake.py](hdx_ms/aav8_sublocalization_uptake.py) |
| A4 uptake sheets | [uptake_pool_a4_pdf.ipynb](hdx_ms/uptake_pool_a4_pdf.ipynb) | [uptake_pool_a4_pdf.py](hdx_ms/uptake_pool_a4_pdf.py) |

## Other Included Tools

- `hdx_ms/scripts/`: back-exchange and Full-D processing, charge alignment,
  peptide-pool merging, uptake plotting, and GraphPad export utilities.
- `hdx_ms/hdx_peptidepool_gui/`: desktop and browser-based PeptidePOOL analysis.
- `hdx_ms/`: individual PNG and Word supplement generation, metal-concentration
  plotting, and corresponding analysis notebooks.
- `bimodal/legacy/`: earlier notebook retained for reference.
- `bimodal/legacy_cli/`: earlier reusable Python module and runner notebook.
- `examples/dataset_specific_woods/`: scripts for particular experimental
  layouts. These require the corresponding user-provided input files and, in
  some cases, a local method notebook; they are not standalone examples.
- `other_assays/`: thermal-shift analysis by DSF.
- `tests/`: synthetic-data checks for PF, PDLA, and GraphPad conversion.

## Running Notebooks

Run notebooks with their own containing directory as the working directory.
For the principal HDX notebooks:

```bash
cd hdx_ms
jupyter lab
```

Put private input files in a local `data/` directory, or change the input paths
in the notebook configuration. Input and output paths are deliberately editable.
For the bimodal notebooks, start Jupyter from `bimodal/` instead. The legacy
runner and its Python module should be run from `bimodal/legacy_cli/`.

Each command-line script describes its arguments through `--help`, except for
the explicitly dataset-specific example scripts:

```bash
python hdx_ms/plot_woods.py --help
python hdx_ms/pf_uptake_overlay.py --help
python hdx_ms/pdla_pf_profiles.py --help
```

The browser GUI can be started with:

```bash
python hdx_ms/hdx_peptidepool_gui/web_app.py --host 127.0.0.1 --port 8765
```

## Tests

From the repository root:

```bash
PYTHONPATH=hdx_ms python -m unittest discover -s tests -v
```

## Scientific Conventions

These scripts were developed for different analysis workflows. Their
normalization, terminal-residue exclusions, charge aggregation, and statistical
settings are not all identical. Check the configuration of the specific script
or notebook before use. In particular, choose the intended `exclude_nterm`
setting for theoretical maxD calculations rather than assuming that every
workflow uses the same value.

The PF overlay uses HDXrate for sequence-dependent intrinsic exchange rates
under an EX2 reference model. PF and experimental pH, temperature, and D2O
fraction must be supplied consistently. Bimodal model selection in the included
notebooks uses Gaussian fits and workflow-specific criteria; it is not by
itself proof of an EX1 mechanism. Non-significance does not establish structural
equivalence.

## Scope and Privacy

The 4 C versus 20 C temperature-correction, temperature-comparison Woods plots,
and all-timepoint significance-analysis code are intentionally excluded from
this upload, together with their tests.

Raw experimental data, generated plots, local dependency directories, notebook
outputs, and personal absolute home-directory paths are not included.
Publication copies use relative configurable paths; the original research
files are unchanged. Historical settings such as example PF values are retained
unless they concern local filesystem paths.

`source_manifest.json` lists the published source files and their SHA-256 hashes.

## License

No distribution license has been selected for this source collection.
Third-party packages retain their respective licenses. HDXrate is a separately
installed dependency and is not vendored in this repository.
