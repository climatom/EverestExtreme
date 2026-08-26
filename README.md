# Everest Extreme-Precipitation Event — Analysis Code

Analysis notebooks accompanying a study of the extreme precipitation event
near Mt. Everest in early October 2025 (with a comparison event from
September 2024 and a companion process-study on Central Himalayan
diabatic damping near the melting layer). The notebooks combine a
regional automatic-weather-station (AWS) network, ERA5-derived synoptic
fields, and simple hydrostatic theory to reconstruct the vertical
temperature structure of the event and place it in its synoptic and
climatological context.

## Repository structure

```
.
├── notebooks/    5 analysis notebooks (see below)
├── data/         minimal input data needed to run them
├── figures/      output figures, written here when you run a notebook
├── scripts/      download_large_data.py — fetches the one file too large for git
├── environment.yml
├── requirements.txt
└── README.md
```

## Notebooks

| Notebook | What it does | Key inputs |
|---|---|---|
| `MainEvent_undercatch.ipynb` | Reconstructs the vertical temperature structure over the Khumbu AWS network during the 2–5 Oct 2025 event (undercatch-adjusted precipitation) and locates the melting layer. | `data/AWS/`, `data/Misc/khumbu_hyps.csv` |
| `MainEvent_undercatch_2024.ipynb` | Same analysis for a comparison event, 25–29 Sep 2024. | `data/2024_Data/`, `data/Misc/khumbu_hyps.csv` |
| `MainEvent_Langtang.ipynb` | Same analysis for the Langtang-region AWS network. | `data/WalterImmerzeel_reformatted/`, `data/Misc/khumbu_hyps.csv` |
| `PlotSynoptic.ipynb` | Synoptic maps/Hovmöller of the event, event-mean Skew-T profiles, and an IVT–T500 extreme-value regression against the full historical record. | `data/Synoptic/` (see note on the large file below) |
| `DiabaticDamping_CentHim_target_elevation.ipynb` | Analytic process study: how a diabatically-buffered 0°C slab damps the local temperature response to background warming at a fixed elevation, in a Central Himalayan hypsometric context. | `data/Misc/central_himalaya_hyps.csv` |

Each notebook opens with a markdown cell describing its method, inputs, and
outputs in more detail.

## Setup

```bash
conda env create -f environment.yml
conda activate everest-extreme
python -m ipykernel install --user --name everest-extreme
```

(`cartopy` and `metpy` depend on system GEOS/PROJ libraries that conda
handles for you; a plain `pip install -r requirements.txt` is provided as a
fallback but is more likely to need extra system packages for cartopy.)

## Running the notebooks

Launch Jupyter **from the `notebooks/` folder** (its default working
directory) so the relative path each notebook uses to find `../data/` and
write to `../figures/` resolves correctly:

```bash
cd notebooks
jupyter lab
```

All five notebooks have been verified to run top-to-bottom in a clean
environment against the data shipped in this repository, except for the IVT
regression section of `PlotSynoptic.ipynb`, which needs one additional file
— see below.

## Data

`data/` contains the minimal subset of the project's data actually read by
these five notebooks (the wider project archive has more station variables,
years, and reanalysis fields than these particular analyses use).

- `data/AWS/`, `data/2024_Data/`, `data/WalterImmerzeel_reformatted/` — AWS
  station observations (temperature, RH, pressure, undercatch-adjusted
  precipitation) plus a `Meta data.csv` manifest per network describing
  which variables each station provides. Stations/variables not flagged in
  the manifest, or not present as a matching CSV, are silently skipped by
  the loading code — this is expected, not a bug (not every station reports
  every variable in every event window).
- `data/Misc/` — area–elevation hypsometry curves for the Khumbu and
  central-Himalaya basins.
- `data/Synoptic/` — ERA5-derived circulation, precipitation, and IVT/Skew-T
  profile products at/around the Everest grid point.

### One file is not stored in this repository

`data/Synoptic/ivt_hourly_everest_bilin.nc` (~167 MB — the full multi-decade
hourly IVT/T500 record needed to compute a climatological extreme-value
threshold) exceeds GitHub's 100 MB per-file limit and is **not tracked in
git**. It is only needed by the last section of `PlotSynoptic.ipynb`; every
other analysis in this repository runs without it.

To obtain it:

```bash
python scripts/download_large_data.py
```

(this requires the maintainer to have first uploaded the file to a
permanent host — e.g. Zenodo/OSF — and filled in `DOWNLOAD_URL` at the top
of that script). Alternatively, place the file manually at
`data/Synoptic/ivt_hourly_everest_bilin.nc`.

## Provenance / reproducibility notes

- These notebooks were originally developed and run on Google Colab
  (`BASE = "/content/drive/MyDrive/..."`, `!pip install ...`, `drive.mount(...)`).
  For this repository, `BASE` was changed to resolve relative to the
  notebook's own location, Colab-only cells were removed, and dependencies
  were moved into `environment.yml`/`requirements.txt`.
- Two deprecated pandas time-frequency aliases (`"1H"`, `"6H"`) were updated
  to their modern lowercase form (`"1h"`, `"6h"`) so the notebooks run under
  current pandas without behaviour change.
- A leftover dead debug cell (`print(rain.units)`, referencing an undefined
  variable) was removed from `PlotSynoptic.ipynb`.
- Everything else — scientific logic, parameters, figure content — is
  unchanged from the original submission notebooks.

## Citation

_Add the manuscript citation / DOI here once available._

## License

_No license has been chosen yet — add one (e.g. MIT for code, CC-BY for
data) before making this repository public._
