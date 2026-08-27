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

The notebooks are stored with their outputs cleared and run top-to-bottom
in a clean environment against the data shipped here, producing every
figure referenced above.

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

## JASMIN pipeline (`Jasmin/`)

`PlotSynoptic.ipynb` reads four ERA5-derived IVT products from
`data/Synoptic/` that are impractical to regenerate on a workstation:

| Product | Used for |
|---|---|
| `ivt_hourly_everest_bilin.nc` | 1979–2025 IVT–T500 extreme-value regression |
| `ivt_all-time_max_over_glaciers.nc` | all-time max 24 h upslope IVT map |
| `everest_z_scores.nc` | standardised `v·q` Hovmöller |
| `everest_event_point_profile_{12,24}.nc` | event-mean Skew-T profiles |

These files are **shipped in the repository**, so JASMIN is not needed to
run the notebooks. `Jasmin/` is the pipeline that regenerates them from
the raw ERA5 model-level archive, for anyone who wants to reproduce them
from scratch or extend the analysis.

It requires JASMIN (or another host with the CEDA ERA5 `an_ml` archive
mounted), SLURM, and `module load jaspy`. Six numbered scripts in
`Jasmin/scripts/` run in the order `00 → 01 → 02 → {03, 04}`, with `05`
depending only on `01`:

| # | Step |
|---|---|
| 00 | expand the configured year range into a month list |
| 01 | `cdo`-subset ERA5 model levels (`u, v, q, t, lnsp`) to the regional box |
| 02 | per year (1979–2025): reconstruct pressure from hybrid coefficients, integrate IVT, locate the 0 °C isotherm, derive `T500` |
| 03 | bilinearly interpolate to the Everest point and merge across years → `ivt_hourly_everest_bilin.nc` |
| 04 | project IVT onto the upslope direction at glacier cells, 24 h running mean, all-time max → `ivt_all-time_max_over_glaciers.nc` |
| 05 | Everest-point profiles around the event and `v·q` z-scores → `everest_event_point_profile_{12,24}.nc`, `everest_z_scores.nc` |

All paths, the domain box, the year range and analysis parameters are set
in `Jasmin/config.sh` — edit the two `EDIT ME` lines and every script
derives the rest. Static inputs the pipeline cannot generate itself (ERA5
L137 hybrid coefficients, surface geopotential, RGI v7 glacier centroids,
and a `v·q` climatology) are bundled in `Jasmin/inputs/`.

See `Jasmin/README.md` for the full walkthrough, resource budget, and the
mapping from each product back to the wider project archive;
`Jasmin/inputs/README-inputs.md` documents each bundled input and its
licensing (the RGI file is CC-BY-4.0 and must be attributed if
redistributed).

## Citation

_Add the manuscript citation / DOI here once available._

## License

_No license has been chosen yet — add one (e.g. MIT for code, CC-BY for
data) before making this repository public._
