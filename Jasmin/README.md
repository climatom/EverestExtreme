# Reproducing the IVT products for the synoptic figure

This folder contains the minimal pipeline that regenerates the three
integrated-water-vapour-transport (IVT) data files read by
`../notebooks/PlotSynoptic.ipynb`:

| Product (written to `../data/Synoptic/`) | Used in `PlotSynoptic.ipynb` |
|---|---|
| `ivt_hourly_everest_bilin.nc` | IVT–T500 extreme-value regression |
| `ivt_all-time_max_over_glaciers.nc` | panel (d): all-time max 24 h upslope IVT |
| `everest_z_scores.nc` | panel (c): standardised `v·q` Hovmöller |
| `everest_event_point_profile_{12,24}.nc` | panel: event-mean Skew-T (co-produced) |

The code is derived from the wider project archive in
`../../Code/` (see *Provenance* below); it has been reduced to the parts
that produce these files, notebooks have been converted to scripts, all
paths are configured in one place, and the previously-manual `cdo` step
is scripted.

---

## 1. Requirements

* **JASMIN** (or any host with the CEDA ERA5 archive mounted at
  `/badc/ecmwf-era5/data/oper/an_ml`), SLURM, and `module load jaspy`
  (provides Python + xarray/numpy/pandas/numba and `cdo`).
* Steps 02–04 process ERA5 model levels for **1979–2025** over the
  regional box. Budget roughly:
  * step 01: ~560 short array tasks, a few GB per month of intermediate;
  * step 02: 47 array tasks, **~340 MB per year** of intermediate
    (`ivt_hourly_<YEAR>.nc`), ~16 GB total;
  * step 04: one memory-heavy job (~64 GB).
* Scratch space: point `WORK_DIR` (in `config.sh`) at a filesystem with
  ~20 GB free. Everything under `WORK_DIR` is disposable once the four
  products exist.

If you only need `everest_z_scores.nc` and the Skew-T profiles
(`everest_event_point_profile_{12,24}.nc`), you can run **step 01 for
Sep–Oct 2025 only** and then **step 05**, skipping 02–04 entirely.

---

## 2. Configure

Edit the two lines marked `EDIT ME` at the top of **`config.sh`**:

```sh
export EVEREST_ROOT=/path/to/EverestExtreme      # your project root
export ERA5_ML_ARCHIVE=/badc/ecmwf-era5/data/oper/an_ml
```

Every script `source`s `config.sh`, so all other paths, the domain box,
the year range and the analysis parameters are derived from there. You
can override any of them from the environment, e.g.
`WORK_DIR=/scratch/$USER/eve sbatch scripts/02_ivt_z0c.sbatch`.

The final products are written directly into `../data/Synoptic/`.

---

## 3. Run order

Run everything from `TC/Jasmin/scripts/`:

```sh
cd TC/Jasmin/scripts
```

| # | Command | Produces | Key inputs |
|---|---|---|---|
| 00 | `bash 00_gen_months.sh` | `$WORK_DIR/months.txt` (one `YYYY MM` per line) and the `--array` range to use for step 01 | year range from `config.sh` |
| 01 | `sbatch --array=0-<N-1> 01_subset_era5_ml.sbatch` | `$ERA5ML_DIR/YYYYMMDD_{u,v,q,t,lnsp}_eve.nc` — ERA5 model levels `cdo`-subset to the box, one file per day+variable | CEDA ERA5 `an_ml` archive |
| 02 | `sbatch 02_ivt_z0c.sbatch` | `$IVT_YEARLY_DIR/ivt_hourly_<YEAR>.nc` (1979–2025) — hourly `ivt`, `ivt_u`, `ivt_v`, `z0C`, `z0C_flag`, `Tmean_500_300`, `T500` on the native grid | step 01 output; `inputs/coefs.csv`, `inputs/z.nc` |
| 03 | `bash 03_remap_merge_everest.sh` | `../data/Synoptic/ivt_hourly_everest_bilin.nc` — step 02 bilinearly interpolated to the Everest point and merged over all years | step 02 output |
| 04 | `sbatch 04_alltime_max_upslope_ivt.sbatch` | `../data/Synoptic/ivt_all-time_max_over_glaciers.nc` — all-time max of the 24 h running-mean upslope IVT at glacier cells | step 02 output; `inputs/z.nc`, `inputs/RGI2000-v7.0-G-15_south_asia_east-attributes.csv` |
| 05 | `sbatch 05_point_profiles_zscores.sbatch` | `../data/Synoptic/everest_event_point_profile_{12,24}.nc` and `../data/Synoptic/everest_z_scores.nc` | step 01 output (Sep–Oct 2025 only); `inputs/coefs.csv`, `inputs/everest_vq_wsq_profile_1979_2025_m9_10.csv` |

`00 → 01 → 02 → {03, 04}` in order; `05` needs only `01`.
Steps 03 and 05 are light enough to run on a login/sci node
(`bash 03_remap_merge_everest.sh`, `bash 05_point_profiles_zscores.py …`)
if you prefer.

After a step, check its `.err`/`.out` files (written next to the
scripts) and, for step 01, `$LOG_DIR/subset_detail/failed_*` for any
days the archive was missing.

---

## 4. What each script does

* **`00_gen_months.sh`** — expands `YEAR_START`–`YEAR_END` into a
  `YYYY MM` list. (from `Code/GenDates.sh`)
* **`01_subset_era5_ml.sh`** / `.sbatch` — for one month, `cdo
  sellonlatbox` + `mergetime` the hourly CEDA ERA5 `an_ml` files into
  daily regional files. (from `Code/SubsetML.sh`; orography `z` dropped —
  it is time-invariant and shipped as `inputs/z.nc`)
* **`02_ivt_z0c.py`** / `.sbatch` — per year: reconstruct pressure from
  hybrid A/B coefficients, integrate `q·u`/`q·v` for IVT (Lavers et al.
  2013), locate the 0 °C isotherm hypsometrically, and derive
  `Tmean_500_300` / `T500`. (verbatim from `Code/IVT_Z0C.py`, de-duplicated:
  the original file was two identical copies concatenated)
* **`03_remap_merge_everest.sh`** — the two `cdo` commands recorded in the
  published file's `history` attribute (`remapbil` to the Everest point,
  then `mergetime`), plus zlib compression so the result is ~10 MB rather
  than ~170 MB. (previously run by hand)
* **`04_alltime_max_upslope_ivt.py`** / `.sbatch` — steepest-ascent unit
  vectors from a smoothed ERA5 orography gradient; glacier mask from RGI
  v7 centroids (±1-cell dilation); project IVT onto the upslope
  direction, clamp ≥ 0, 24 h running mean, then the max over
  1979–2025 at each glacier cell. (from
  `Code/ExploreIVT_updated_alltime_max_map.ipynb`; top-N event table,
  maps and sanity plots removed)
* **`05_point_profiles_zscores.py`** / `.sbatch` — bilinearly
  interpolate `q,u,v,t,lnsp` to the Everest point for ±14 days around the
  event; save the 12 h and 24 h profile windows; interpolate `v·q` to the
  climatological pressure grid and standardise against the 1979–2025
  Sep–Oct climatology. (from `Code/AnalyseAll.ipynb`, cells 1 and 3; the
  Hovmöller plot removed and the in-memory point series passed straight
  through)

---

## 5. Bundled inputs

`inputs/` holds the four static / precomputed files the pipeline needs
that have no generator in this package. See **`inputs/README-inputs.md`**
for what each one is, how it was made, and licensing (the RGI file is
CC-BY-4.0 and must be attributed).

---

## 6. Provenance

Full mapping from these products back to the original archive:

* `ivt_hourly_everest_bilin.nc` ← `Code/IVT_Z0C.py` (annual files) +
  manual `cdo remapbil`/`mergetime` (recorded in the file's `history`).
* `ivt_all-time_max_over_glaciers.nc` ←
  `Code/ExploreIVT_updated_alltime_max_map.ipynb`.
* `everest_z_scores.nc`, `everest_event_point_profile_{12,24}.nc` ←
  `Code/AnalyseAll.ipynb`.
* Shared upstream: `Code/GenDates.sh`, `Code/SubsetML.sh`
  (+ `SubsetML.sbatch`).
* `inputs/everest_vq_wsq_profile_1979_2025_m9_10.csv` ← `Code/IVT.py
  --months 9,10 --start_year 1979 --end_year 2025` (bundled precomputed;
  reproducing it needs the same ERA5 archive as step 01).

Out of scope here (separate, simple ERA5 downloads): the precipitation
maps `2025277.*.nc` (`Code/GetERA5_precip.py`) and the 500 hPa
circulation `era5_circulation.nc` (`Code/GetERA5_PL.py`) also read by
`PlotSynoptic.ipynb`.
