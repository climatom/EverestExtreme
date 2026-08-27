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
├── Jasmin/       JASMIN pipeline that regenerates the IVT inputs in
│                 data/Synoptic/ from ERA5 (see Jasmin/README.md)
├── environment.yml
├── requirements.txt
└── README.md
```

The notebooks run from the shipped `data/`. `Jasmin/` is only needed to
regenerate the ERA5-derived IVT products from scratch on JASMIN.

## Notebooks

| Notebook | What it does | Key inputs |
|---|---|---|
| `MainEvent_undercatch.ipynb` | Reconstructs the vertical temperature structure over the Khumbu AWS network during the 2–5 Oct 2025 event (undercatch-adjusted precipitation) and locates the melting layer. | `data/AWS/` |
| `MainEvent_undercatch_2024.ipynb` | Same analysis for a comparison event, 25–29 Sep 2024. | `data/2024_Data/` |
| `MainEvent_Langtang.ipynb` | Same analysis for the Langtang-region AWS network. | `data/WalterImmerzeel_reformatted/` |
| `PlotSynoptic.ipynb` | Synoptic maps/Hovmöller of the event, event-mean Skew-T profiles, and an IVT–T500 extreme-value regression against the full historical record. | `data/Synoptic/` |
| `DiabaticDamping.ipynb` | Analytic process study: how a diabatically-buffered 0°C slab damps the local temperature response to background warming at a fixed elevation, in a Central Himalayan hypsometric context. | `data/Misc/south_asia_east_hyps.csv` |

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
environment against the data shipped in this repository, producing every
figure referenced above. They are stored with their outputs cleared; run
them to regenerate the figures in `figures/`.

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
- `data/Misc/` — area–elevation hypsometry curves. `DiabaticDamping.ipynb`
  reads `south_asia_east_hyps.csv`; `khumbu_hyps.csv` and
  `central_himalaya_hyps.csv` are retained for reference but are not read by
  the notebooks in their current form.
- `data/Synoptic/` — ERA5-derived circulation, precipitation, and IVT/Skew-T
  profile products at/around the Everest grid point, including the full
  1979–2025 hourly IVT/T500 record at the Everest grid point
  (`ivt_hourly_everest_bilin.nc`) used by `PlotSynoptic.ipynb`'s
  climatological extreme-value regression.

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
- `data/Synoptic/ivt_hourly_everest_bilin.nc` was originally 167 MB —
  over GitHub's 100 MB file limit — despite holding only ~11.5 MB of actual
  data (412,008 hourly timesteps × 7 variables, float32, at a single
  point). The bloat was all storage overhead: the file was written with a
  `(1, 1, 1)` chunk shape (one HDF5 chunk per single number, ~2.9M chunks)
  and no compression, a `cdo mergetime` artifact. Re-saving it with one
  contiguous chunk per variable and zlib compression brought it to 9.5 MB.
  Every value, NaN pattern, coordinate, and attribute was verified
  bit-for-bit identical before/after (`np.array_equal`), and
  `PlotSynoptic.ipynb`'s regression output is unchanged — this was a
  storage-layout fix, not a data change.
- The notebooks were then pruned to their essential elements for release:
  dead code (unused helper functions and variables, an unused RH-profile
  interpolation path, redundant/unused imports, leftover scratch and
  display-only cells, and commented-out code blocks) was removed, and cell
  outputs were cleared. No computation that feeds a figure or a reported
  number was touched.
- Everything else — scientific logic, parameters, figure content — is
  unchanged from the original submission notebooks.

## Citation

_Add the manuscript citation / DOI here once available._

## License

_No license has been chosen yet — add one (e.g. MIT for code, CC-BY for
data) before making this repository public._
