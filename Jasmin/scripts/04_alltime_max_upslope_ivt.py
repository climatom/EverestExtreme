#!/usr/bin/env python3
"""
04_alltime_max_upslope_ivt.py

All-time (1979-2025) maximum of the 24 h running-mean *upslope* IVT at
every ERA5 grid cell that contains (or neighbours) a glacier.

Method
------
1. Terrain height h = z/g from the orography file, on the IVT grid.
2. Steepest-ascent ("upslope") unit vector per cell from a 3x3-smoothed
   gradient of h.
3. Glacier mask: cells containing >= 1 RGI v7 glacier centroid, dilated
   by +/-1 cell in lat and lon.
4. For each year: upslope IVT = IVT . upslope_unit_vector at the glacier
   cells; negatives set to 0; 24 h trailing running mean.
5. Concatenate all years, take the max over time at each cell.

Output
------
<out>  (default: <repo>/data/Synoptic/ivt_all-time_max_over_glaciers.nc)
    variable ivt_upslope_24h_alltime_max(latitude, longitude)

Converted from Code/ExploreIVT_updated_alltime_max_map.ipynb (cells 0 and
1); the top-N event table, all plotting and the interactive sanity
checks have been removed.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

G = 9.80665  # m s-2


# ----------------------------------------------------------------------
# Terrain / slope helpers
# ----------------------------------------------------------------------
def ensure_lon_180(lon):
    return ((lon + 180) % 360) - 180


def terrain_height_m(ds):
    if "z" not in ds.data_vars:
        raise KeyError(f"'z' not found in orography file; have {list(ds.data_vars)}")
    h = (ds["z"] / G).rename("hgt")
    h.attrs.update(units="m", long_name="Terrain height (z/g)")
    return h


def gradients_m_per_km(hgt):
    """dz/dx (east) and dz/dy (north) in m per km."""
    R = 6_371_000.0
    m_per_deg = np.deg2rad(1.0) * R
    lat_rad = np.deg2rad(hgt["latitude"])

    dh_dlon = hgt.differentiate("longitude")
    dh_dlat = hgt.differentiate("latitude")

    m_per_deg_lon = (m_per_deg * np.cos(lat_rad)).clip(min=1e-6)
    dzdx = (dh_dlon / (m_per_deg_lon / 1000.0)).rename("dzdx")
    dzdy = (dh_dlat / (m_per_deg / 1000.0)).rename("dzdy")
    return dzdx, dzdy


def smooth_gradients(dzdx, dzdy, window=3):
    kw = dict(latitude=window, longitude=window, center=True)
    return (dzdx.rolling(**kw).mean(), dzdy.rolling(**kw).mean())


def upslope_unit_vectors(dzdx_s, dzdy_s):
    """Unit vectors (east, north) pointing in the steepest-ascent direction."""
    mag = np.hypot(dzdx_s, dzdy_s)
    mag_safe = mag.where(mag > 0, other=np.nan)
    ux_up = (dzdx_s / mag_safe).rename("ux_up")
    uy_up = (dzdy_s / mag_safe).rename("uy_up")
    return ux_up, uy_up


# ----------------------------------------------------------------------
# Glacier mask
# ----------------------------------------------------------------------
def build_glacier_mask(era_lat, era_lon, rgi_csv, dilate=1):
    glac = pd.read_csv(rgi_csv)
    glat = glac["cenlat"].to_numpy()
    glon = np.mod(glac["cenlon"].to_numpy(), 360.0)  # match ERA5 0-360 longitudes

    nlat, nlon = era_lat.size, era_lon.size
    dlat = np.median(np.abs(np.diff(era_lat))) if nlat > 1 else 0.25
    dlon = np.median(np.abs(np.diff(era_lon))) if nlon > 1 else 0.25

    mask = np.zeros((nlat, nlon), dtype=bool)
    for la, lo in zip(glat, glon):
        if not (era_lat.min() - dlat <= la <= era_lat.max() + dlat):
            continue
        if not (era_lon.min() - dlon <= lo <= era_lon.max() + dlon):
            continue
        i0 = int(np.argmin(np.abs(era_lat - la)))
        j0 = int(np.argmin(np.abs(era_lon - lo)))
        for di in range(-dilate, dilate + 1):
            for dj in range(-dilate, dilate + 1):
                i, j = i0 + di, j0 + dj
                if 0 <= i < nlat and 0 <= j < nlon:
                    mask[i, j] = True
    return mask


# ----------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------
def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--ivt_dir", required=True,
                   help="Directory of annual ivt_hourly_<YEAR>.nc files (step 02).")
    p.add_argument("--orog", required=True, help="Orography file (surface geopotential 'z').")
    p.add_argument("--rgi", required=True, help="RGI v7 glacier attributes CSV.")
    p.add_argument("--out", required=True, help="Output NetCDF path.")
    p.add_argument("--start_year", type=int, default=1979)
    p.add_argument("--end_year", type=int, default=2025)
    p.add_argument("--nhours", type=int, default=24, help="Running-mean window (hours).")
    args = p.parse_args()

    ivt_dir = Path(args.ivt_dir)
    template = ivt_dir / f"ivt_hourly_{args.start_year}.nc"

    print(f"[grid]   template {template}")
    ivt_ex = xr.open_dataset(template, drop_variables=["z0C_flag"])
    era_lat = ivt_ex.latitude.values
    era_lon = ivt_ex.longitude.values
    print(f"         nlat={era_lat.size} nlon={era_lon.size}")

    print(f"[orog]   {args.orog}")
    orog = xr.open_dataset(args.orog)
    for tdim in ("time", "valid_time"):
        if tdim in orog.dims:
            orog = orog.isel({tdim: 0}, drop=True)
    orog = orog.sel(latitude=ivt_ex.latitude, longitude=ivt_ex.longitude)

    print(f"[glacier] {args.rgi}")
    glac_mask = build_glacier_mask(era_lat, era_lon, args.rgi)
    glac_mask_da = xr.DataArray(
        glac_mask, dims=("latitude", "longitude"),
        coords={"latitude": ivt_ex.latitude, "longitude": ivt_ex.longitude},
        name="glacier_mask",
    )
    print(f"         {int(glac_mask_da.sum())} glacier cells "
          f"({float(glac_mask_da.mean()):.3f} of domain)")

    # Upslope unit vectors at the glacier cells
    hgt = terrain_height_m(orog)
    dzdx_s, dzdy_s = smooth_gradients(*gradients_m_per_km(hgt), window=3)
    ux_up, uy_up = upslope_unit_vectors(dzdx_s, dzdy_s)

    mask_st = glac_mask_da.stack(point=("latitude", "longitude"))
    keep = mask_st.where(mask_st, drop=True)["point"]
    ux_up_g = ux_up.stack(point=("latitude", "longitude")).sel(point=keep)
    uy_up_g = uy_up.stack(point=("latitude", "longitude")).sel(point=keep)

    # Per-year: project IVT onto upslope, clamp >=0, running mean
    per_year = []
    for y in range(args.start_year, args.end_year + 1):
        f = ivt_dir / f"ivt_hourly_{y}.nc"
        if not f.exists():
            raise FileNotFoundError(f)
        print(f"[year]   {y}")
        ds = (xr.open_dataset(f, drop_variables=["z0C_flag"])[["ivt_u", "ivt_v"]]
              .stack(point=("latitude", "longitude")).sel(point=keep))
        ux_b, _ = xr.broadcast(ux_up_g, ds["ivt_u"])
        uy_b, _ = xr.broadcast(uy_up_g, ds["ivt_v"])
        upslope = (ds["ivt_u"] * ux_b + ds["ivt_v"] * uy_b)
        upslope = upslope.where(upslope > 0, other=0.0)
        upslope_24h = upslope.rolling(time=args.nhours, center=False,
                                      min_periods=args.nhours).mean()
        per_year.append(upslope_24h)

    print("[concat] all years")
    allyrs = xr.concat(per_year, dim="time").sortby("time")

    alltime_max = allyrs.max(dim="time", skipna=True).rename("ivt_upslope_24h_alltime_max")
    alltime_max.attrs["long_name"] = "All-time maximum 24h mean upslope IVT"
    alltime_max.attrs["note"] = (
        f"Maximum over time at each glacier grid cell; {args.nhours} h "
        "running mean, non-upslope hours set to zero; glacier mask dilated "
        "by +/-1 grid cell."
    )
    alltime_max.attrs["units"] = ivt_ex["ivt_v"].attrs.get("units", "kg m-1 s-1")

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    alltime_max.unstack("point").to_netcdf(out)
    print(f"[done]   wrote {out}")


if __name__ == "__main__":
    main()
