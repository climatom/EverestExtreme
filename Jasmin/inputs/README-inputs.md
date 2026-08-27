# Bundled inputs

Four static / precomputed files that the pipeline needs but does not
generate. They are shipped here so the package is self-contained.

---

### `coefs.csv` — ERA5 L137 hybrid vertical coordinate

The ECMWF IFS 137-level ("L137") model-level definition: the hybrid
sigma–pressure coefficients used to reconstruct pressure from surface
pressure, `p(k+½) = a(k+½) + b(k+½)·p_s`.

* Columns: `n` (half-level index, 0…137), `a` (Pa), `b` (dimensionless),
  `ph` (reference half-level pressure, hPa, for `p_s = 1013.25 hPa`).
* 138 rows (one per half-level); `a[0]=b[0]=0`, `b[137]=1`.
* Source: ECMWF, *IFS Documentation – L137 model level definitions*
  (`https://confluence.ecmwf.int/display/UDOC/L137+model+level+definitions`).
* Used by steps 02 and 05.

### `z.nc` — ERA5 surface geopotential (orography)

Global ERA5 geopotential `z` (parameter 129, m² s⁻²) at 0.25°, a single
time step (the field is time-invariant at the surface). Terrain height is
`z / 9.80665`. Downloaded from the Copernicus CDS as GRIB and converted
with cfgrib; the pipeline subsets it to the IVT grid at run time.

* Used by steps 02 (0 °C-isotherm terrain clipping) and 04 (slope /
  upslope direction).
* Equivalent: any single-time ERA5 `z` field covering the domain box.

### `RGI2000-v7.0-G-15_south_asia_east-attributes.csv` — glacier locations

Randolph Glacier Inventory **version 7.0**, first-order region **15
(South Asia East)**, per-glacier attribute table. Only the centroid
columns `cenlon` / `cenlat` are used, to build the glacier grid-cell
mask in step 04.

* Source: RGI Consortium, distributed by NSIDC
  (`https://nsidc.org/data/nsidc-0770`) / GLIMS
  (`https://www.glims.org/rgi_user_guide/`).
* **Licence: CC-BY-4.0.** If you redistribute this file, cite:
  *RGI Consortium (2023). Randolph Glacier Inventory – A Dataset of
  Global Glacier Outlines, Version 7.0. NSIDC.
  https://doi.org/10.5067/f6jmovy5navz*

### `everest_vq_wsq_profile_1979_2025_m9_10.csv` — `v·q` climatology

1979–2025 September–October mean and standard deviation of the meridional
moisture flux `v·q` (and wind-speed·q, unused here) at the Everest grid
point, on a 500 Pa pressure grid, used to standardise `vq_z` in step 05.

* Columns: `pressure_Pa`, `vq_mean`, `vq_std`, `wsq_mean`, `wsq_std`,
  `n_samples`.
* Produced by `../../../Code/IVT.py --months 9,10 --start_year 1979
  --end_year 2025 --pmin 1000 --pmax 56600 --pstep 500` (see
  `Code/IVT.sbatch`). Bundled precomputed because regenerating it needs
  the full 1979–2025 ERA5 model-level archive (the same data step 01
  subsets).
