#!/usr/bin/env python3
"""
05_point_profiles_zscores.py

Everest-gridpoint vertical products for the synoptic figure:

  1. everest_event_point_profile_24.nc / _12.nc
       q, u, v, t, lnsp bilinearly interpolated to the Everest point, for
       the 24 h and 12 h maximum-precipitation windows of 4 Oct 2025
       (used for the Skew-T panel).

  2. everest_z_scores.nc
       v*q on model levels, interpolated to the climatological pressure
       grid, and standardised against the 1979-2025 September-October
       climatology (variable vq_z; used for the Hovmoller panel).

Converted from Code/AnalyseAll.ipynb (cells 1 and 3): the in-memory point
series is passed straight from stage 1 to stage 2 (the notebook re-read
it from an intermediate file), and the Hovmoller plot has been removed.

Only ERA5 daily files within +/-`pad_days` of the event centre are
needed, so step 01 can be run for Sep-Oct 2025 alone if the full IVT
pipeline (steps 02-04) is not required.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr


# ----------------------------------------------------------------------
# Helpers (verbatim from AnalyseAll.ipynb / PlotSynoptic.ipynb)
# ----------------------------------------------------------------------
def build_dp_and_pmid(ps, a, b, level_coord, *, half_dim=None):
    if not isinstance(ps, xr.DataArray):
        raise TypeError("ps must be an xarray.DataArray")
    if not isinstance(a, xr.DataArray) or not isinstance(b, xr.DataArray):
        raise TypeError("a and b must be xarray.DataArray objects")

    if isinstance(level_coord, xr.DataArray):
        level_vals = level_coord.values
        nlev = level_coord.size
    else:
        level_vals = np.asarray(level_coord)
        nlev = level_vals.size

    if half_dim is None:
        if "half_level" in a.dims:
            half_dim = "half_level"
        else:
            if len(a.dims) != 1:
                raise ValueError(f"Could not infer half-level dim; a.dims={a.dims}.")
            half_dim = a.dims[0]

    if half_dim != "half_level":
        a = a.rename({half_dim: "half_level"})
        b = b.rename({half_dim: "half_level"})

    if a.dims != ("half_level",) or b.dims != ("half_level",):
        raise ValueError(f"a and b must be 1D over half_level. Got {a.dims}, {b.dims}")

    n_half = a.sizes["half_level"]
    if n_half != nlev + 1:
        raise ValueError(
            f"Hybrid coef length mismatch: n_half={n_half} but nlev={nlev} "
            f"(expected n_half = nlev + 1 = {nlev + 1})."
        )

    p_half = a + b * ps
    dp = p_half.diff("half_level")
    p0 = p_half.isel(half_level=slice(0, -1))
    p1 = p_half.isel(half_level=slice(1, None))
    p_mid = xr.DataArray(0.5 * (p0.data + p1.data), dims=p0.dims,
                         coords=p0.coords, name="p_mid_half")

    dp = dp.rename({"half_level": "level"}).assign_coords(level=("level", level_vals))
    p_mid = p_mid.rename({"half_level": "level"}).assign_coords(level=("level", level_vals))

    want = [d for d in ("time", "level") if d in dp.dims]
    want += [d for d in dp.dims if d not in want]
    dp = dp.transpose(*want)
    p_mid = p_mid.transpose(*want)

    dp.name = "dp"
    dp.attrs["units"] = "Pa"
    p_mid.name = "p_mid"
    p_mid.attrs["units"] = "Pa"
    return dp, p_mid


def read_climatology_pressure_mean_std(csv_path):
    clim = pd.read_csv(csv_path)
    pcol = next((c for c in ["pressure", "pressure_Pa", "p", "p_Pa"] if c in clim.columns), None)
    mcol = next((c for c in ["vq_mean", "mean_vq", "mean"] if c in clim.columns), None)
    scol = next((c for c in ["vq_std", "std_vq", "std", "sd"] if c in clim.columns), None)
    if pcol is None or mcol is None or scol is None:
        raise ValueError(f"Need pressure+mean+std columns in {csv_path}; have {list(clim.columns)}")

    p = clim[pcol].to_numpy(dtype=np.float64)
    mu = clim[mcol].to_numpy(dtype=np.float64)
    sd = clim[scol].to_numpy(dtype=np.float64)

    order = np.argsort(p)
    p, mu, sd = p[order], mu[order], sd[order]
    if np.nanmax(p) < 2000.0:      # hPa -> Pa
        p = p * 100.0
    sd = np.where(np.isfinite(sd) & (sd > 0.0), sd, np.nan)
    return p, mu, sd


def interp_profile_to_pressures(p_prof, x_prof, target_p):
    out = np.full(target_p.shape, np.nan, dtype=np.float64)
    m = np.isfinite(p_prof) & np.isfinite(x_prof)
    if m.sum() < 2:
        return out
    p_use = np.asarray(p_prof[m], dtype=np.float64)
    x_use = np.asarray(x_prof[m], dtype=np.float64)
    idx = np.argsort(p_use)
    p_use, x_use = p_use[idx], x_use[idx]
    inside = (target_p >= p_use[0]) & (target_p <= p_use[-1])
    if inside.any():
        out[inside] = np.interp(target_p[inside], p_use, x_use)
    return out


# ----------------------------------------------------------------------
# Stage 1: build the Everest point series and the profile subsets
# ----------------------------------------------------------------------
def build_point_series(daily_dir, lat, lon, t0, t1):
    daily_dir = Path(daily_dir)
    days = pd.date_range(t0.floor("D"), t1.floor("D"), freq="D")
    files = [
        str(daily_dir / f"{d:%Y%m%d}_{v}_eve.nc")
        for d in days for v in ("q", "u", "v", "t", "lnsp")
    ]
    files = [f for f in files if Path(f).exists()]
    if not files:
        raise FileNotFoundError(f"No *_eve.nc files for {t0.date()}..{t1.date()} in {daily_dir}")

    def preprocess(ds):
        return ds.sel(time=slice(t0, t1)) if "time" in ds.coords else ds

    print(f"[open]   {len(files)} daily files")
    ds = xr.open_mfdataset(files, combine="by_coords", preprocess=preprocess,
                           parallel=True, chunks={"time": 24})

    def find_var(ds, name):
        return name if name in ds.data_vars else None

    got = {n: find_var(ds, n) for n in ("q", "u", "v", "t", "lnsp")}
    missing = [n for n, v in got.items() if v is None]
    if missing:
        raise ValueError(f"Missing variables {missing}; found {list(ds.data_vars)}")

    if ds.latitude.size > 1 and float(ds.latitude[0]) > float(ds.latitude[-1]):
        ds = ds.sortby("latitude")
    if ds.longitude.size > 1 and float(ds.longitude[0]) > float(ds.longitude[-1]):
        ds = ds.sortby("longitude")

    print(f"[interp] to point ({lat}, {lon})")
    ds_pt = ds[["q", "u", "v", "t", "lnsp"]].interp(
        latitude=lat, longitude=lon, method="linear").load()
    return ds_pt


# ----------------------------------------------------------------------
# Stage 2: v*q -> pressure -> z-score
# ----------------------------------------------------------------------
def build_zscores(ds_pt, coefs_csv, clim_csv, out_fn):
    coefs = pd.read_csv(coefs_csv)
    a = xr.DataArray(coefs["a"].to_numpy(np.float64), dims=["half_level"],
                     coords={"half_level": np.arange(coefs["a"].size)})
    b = xr.DataArray(coefs["b"].to_numpy(np.float64), dims=["half_level"],
                     coords={"half_level": np.arange(coefs["b"].size)})

    q, v, lnsp_da = ds_pt["q"], ds_pt["v"], ds_pt["lnsp"]
    ps = np.exp(lnsp_da).astype(np.float64)
    ps.name = "ps"
    ps.attrs["units"] = "Pa"

    dp, p_mid = build_dp_and_pmid(ps, a, b, q["level"])
    assert dp.sizes["level"] == q.sizes["level"] == p_mid.sizes["level"]

    vq_ml = (v * q).astype(np.float64)
    vq_ml.name = "vq_ml"
    vq_ml.attrs["units"] = "m s-1 * kg kg-1"

    target_ps, mu, sd = read_climatology_pressure_mean_std(clim_csv)
    nt, npres = vq_ml.sizes["time"], target_ps.size

    p_vals = np.asarray(p_mid.values, dtype=np.float64)
    vq_vals = np.asarray(vq_ml.values, dtype=np.float64)
    vq_p = np.full((nt, npres), np.nan, dtype=np.float64)
    for ti in range(nt):
        vq_p[ti, :] = interp_profile_to_pressures(p_vals[ti, :], vq_vals[ti, :], target_ps)

    vq_interp = xr.DataArray(vq_p, dims=("time", "pressure"),
                             coords={"time": vq_ml["time"], "pressure": target_ps},
                             name="vq_interp")
    vq_interp.attrs["units"] = vq_ml.attrs["units"]

    mu_da = xr.DataArray(mu, dims=("pressure",), coords={"pressure": target_ps}, name="vq_mean")
    sd_da = xr.DataArray(sd, dims=("pressure",), coords={"pressure": target_ps}, name="vq_std")

    vq_z = ((vq_interp - mu_da) / sd_da)
    vq_z.name = "vq_z"
    vq_z.attrs["units"] = "1"

    ds_full = xr.Dataset({
        "vq_ml": vq_ml, "vq_interp": vq_interp, "vq_z": vq_z,
        "vq_mean": mu_da, "vq_std": sd_da,
        "ps": ps, "p_mid": p_mid, "dp": dp,
    })
    Path(out_fn).parent.mkdir(parents=True, exist_ok=True)
    ds_full.to_netcdf(out_fn)
    print(f"[done]   wrote {out_fn}")


# ----------------------------------------------------------------------
def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--daily_dir", required=True, help="Directory of YYYYMMDD_<var>_eve.nc files.")
    p.add_argument("--coefs", required=True, help="ERA5 L137 hybrid A/B CSV.")
    p.add_argument("--clim_csv", required=True, help="1979-2025 Sep-Oct v*q profile climatology CSV.")
    p.add_argument("--out_dir", required=True, help="Where to write the three NetCDF products.")
    p.add_argument("--lat", type=float, default=27.9881)
    p.add_argument("--lon", type=float, default=86.9250)
    p.add_argument("--event_centre", default="2025-10-05")
    p.add_argument("--pad_days", type=int, default=14)
    args = p.parse_args()

    out_dir = Path(args.out_dir)
    t_event = pd.Timestamp(args.event_centre)
    t0 = t_event - pd.Timedelta(days=args.pad_days)
    t1 = t_event + pd.Timedelta(days=args.pad_days)

    ds_pt = build_point_series(args.daily_dir, args.lat, args.lon, t0, t1)

    # 24 h and 12 h maximum-precipitation windows of 4 Oct 2025
    win24 = slice("2025-10-04 00:00", "2025-10-04 23:00")
    win12 = slice("2025-10-04 10:00", "2025-10-04 21:00")
    out_dir.mkdir(parents=True, exist_ok=True)
    ds_pt.sel(time=win24).to_netcdf(out_dir / "everest_event_point_profile_24.nc")
    ds_pt.sel(time=win12).to_netcdf(out_dir / "everest_event_point_profile_12.nc")
    print(f"[done]   wrote everest_event_point_profile_{{12,24}}.nc")

    build_zscores(ds_pt, args.coefs, args.clim_csv, out_dir / "everest_z_scores.nc")


if __name__ == "__main__":
    main()
