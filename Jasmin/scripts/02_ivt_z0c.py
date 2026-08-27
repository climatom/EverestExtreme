#!/usr/bin/env python3
"""
Compute hourly IVT components, IVT magnitude, the height of the 0°C isotherm,
mass-weighted mean temperature between 500–300 hPa, and temperature at 500 hPa
on the native (time, lat, lon) grid, and write ONE ANNUAL NetCDF per year,
PADDED onto a complete hourly time axis with NaNs where any day/hour is missing.

Designed for SLURM job arrays: run once per year via --year.

Inputs (per day, in --in_dir):
  YYYYMMDD_u_eve.nc       Zonal wind (m s-1) on model levels
  YYYYMMDD_v_eve.nc       Meridional wind (m s-1) on model levels
  YYYYMMDD_q_eve.nc       Specific humidity (kg kg-1) on model levels
  YYYYMMDD_t_eve.nc       Temperature (K) on model levels
  YYYYMMDD_lnsp_eve.nc    ln(surface pressure in Pa) on model surface

Orography (single file, passed via --orog_file; see Jasmin/inputs/z.nc):
    - variable 'z' is surface geopotential (m^2 s^-2)
    - converted here to metres via z / g
    - this is global at 0.25°, and is subset to the regional ERA5-ML domain.

Hybrid A/B coefficients (half-levels) are provided via --ab_file as a CSV with
columns: a, b. These are assumed to correspond to the vertical "half_level"
dimension in the input model data (number of half-levels = number of full levels + 1).

Outputs (per year, in --out_dir):
  ivt_hourly_<YEAR>.nc   (Dataset with variables:
                          ivt, ivt_u, ivt_v,
                          z0C, z0C_flag,
                          Tmean_500_300, T500)
    dims: time, latitude, longitude

  Variables:
    ivt_u          : Integrated water vapour transport (zonal, eastward)       [kg m-1 s-1]
    ivt_v          : Integrated water vapour transport (meridional, northward) [kg m-1 s-1]
    ivt            : Integrated water vapour transport magnitude               [kg m-1 s-1]
    z0C            : Height of the 0°C isotherm above sea level                [m]
    z0C_flag       : Method flag:
                       0 = 0°C found by interpolation within the model column
                       1 = 0°C level lies below the lowest model level; height
                           clipped to terrain (z0C = orography)
                      -1 = missing (no solution / missing data)
    Tmean_500_300  : Mass-weighted mean air temperature between 500–300 hPa    [K]
    T500           : Air temperature at 500 hPa (log-linear in pressure)       [K]

IVT definition (Lavers et al. 2013):
  IVT_u = (1/g) ∫ q u dp
  IVT_v = (1/g) ∫ q v dp
  |IVT| = sqrt(IVT_u^2 + IVT_v^2)

0°C isotherm height:
  - For each (time, lat, lon) column:
      1. Reconstruct pressure at half-levels using hybrid A/B and surface pressure.
      2. Build layer-mean virtual temperature T_v = T (1 + 0.61 q).
      3. Compute layer thickness via the hypsometric equation:
           Δz = (R_d T_v / g) ln(p_lower / p_upper)   [always positive]
      4. Sort layers by pressure (bottom to top: highest p to lowest p), accumulate Δz
         from the surface (orography) upwards to obtain heights at full levels.
      5. Restrict search for T=0°C to levels with mid-level pressure
         p_mid > P_SEARCH_MIN (default 100 hPa = 10 000 Pa).
      6. Within that pressure range, find the first crossing of T(z) = 0°C going upward:
           - If a sign change occurs between levels → linear interpolation (flag=0).
           - If no crossing and the whole column in that range is ≤ 0°C → 0°C lies
             beneath the lowest model level; set z0C = orog, flag=1.
           - Else (e.g. column entirely warm or too few valid levels) → z0C = NaN,
             flag=0 (and stored as -1 in z0C_flag in the annual file).

Optional vertical mask:
  --pthresh (Pa): keep only layers where mid-level pressure <= pthresh
  (set --pthresh 0 to disable) — this affects IVT but NOT the 0°C computation
  or the temperature diagnostics, which always use the full column (within
  p_mid > P_SEARCH_MIN for 0°C) for thermodynamic consistency.

Missing inputs:
  - By default, missing/broken days are left as NaNs in the annual file.
  - Use --no-skip-missing to error out if any day fails.

Logging:
  - Logs to stdout with timestamps and levels, suitable for SLURM output capture.
  - Use --debug for per-day basic stats and one-column z0C diagnostics.
"""

import argparse
from pathlib import Path
from datetime import datetime, timezone

import numpy as np
import xarray as xr
import numba as nb
import pandas as pd

# -------------------------------------------------------------------
# Constants
# -------------------------------------------------------------------
G = 9.80665   # m s^-2
R_D = 287.06  # J kg-1 K-1 (dry-air gas constant)
ZERO_C = 273.15  # K

# Limit search for 0°C crossing to pressures above this (Pa).
# 200 hPa is  the tropopause; freezing level should not be above this.
P_SEARCH_MIN = 20000.0  # Pa (100 hPa)

# Pressure levels (Pa) for temperature diagnostics
P_T500 = 50000.0       # 500 hPa
P_TOP_500_300 = 30000.0   # 300 hPa
P_BOTTOM_500_300 = 50000.0  # 500 hPa

# Global copies of hybrid coefficients for Numba (set in load_ab)
A_COEF = np.empty(0, dtype=np.float64)
B_COEF = np.empty(0, dtype=np.float64)

# Global debug flag (set in main())
DEBUG = False


# -------------------------------------------------------------------
# Logging helpers
# -------------------------------------------------------------------
def log(msg: str, level: str = "INFO"):
    """
    Simple timestamped logger for SLURM jobs.
    """
    global DEBUG
    if level == "DEBUG" and not DEBUG:
        return
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{ts} {level}] {msg}", flush=True)


# -------------------------------------------------------------------
# Numba IVT component kernels (float32 for speed/memory)
# -------------------------------------------------------------------
@nb.njit(fastmath=True)
def ivt_u_4d(u, q, dp):
    nt, nk, ny, nx = u.shape
    out = np.empty((nt, ny, nx), dtype=np.float32)
    for t in range(nt):
        for j in range(ny):
            for i in range(nx):
                s = 0.0
                for k in range(nk):
                    s += q[t, k, j, i] * u[t, k, j, i] * dp[t, k, j, i]
                out[t, j, i] = s / G
    return out


@nb.njit(fastmath=True)
def ivt_v_4d(v, q, dp):
    nt, nk, ny, nx = v.shape
    out = np.empty((nt, ny, nx), dtype=np.float32)
    for t in range(nt):
        for j in range(ny):
            for i in range(nx):
                s = 0.0
                for k in range(nk):
                    s += q[t, k, j, i] * v[t, k, j, i] * dp[t, k, j, i]
                out[t, j, i] = s / G
    return out


# -------------------------------------------------------------------
# Utilities
# -------------------------------------------------------------------
def load_ab(ab_path: str | Path):
    """
    Load hybrid A/B half-level coefficients from CSV with columns: a,b.

    Also populates global A_COEF / B_COEF numpy arrays for use in Numba kernels
    that work per-column.
    """
    global A_COEF, B_COEF

    log(f"Loading hybrid coefficients from {ab_path}", "INFO")
    coefs = pd.read_csv(ab_path)
    if "a" not in coefs.columns or "b" not in coefs.columns:
        raise ValueError(f"{ab_path} must contain 'a' and 'b' columns.")

    a_vals = coefs["a"].values.astype(np.float64)
    b_vals = coefs["b"].values.astype(np.float64)

    if a_vals.shape != b_vals.shape:
        raise ValueError("a and b arrays must have the same length.")

    if a_vals.size < 2:
        raise ValueError("Need at least 2 half-levels (len(a), len(b) >= 2).")

    A_COEF = a_vals
    B_COEF = b_vals

    log(f"Loaded hybrid coefficients: n_half={A_COEF.size}", "INFO")

    a = xr.DataArray(a_vals, dims=["half_level"])
    b = xr.DataArray(b_vals, dims=["half_level"])
    return a, b


def day_bounds(date_str: str):
    day0 = pd.to_datetime(date_str, format="%Y%m%d")
    day1 = day0 + pd.Timedelta(days=1)
    return day0, day1


def open_day_vars(date_str: str, in_dir: str | Path):
    """
    Open u, v, q, T, lnsp DataArrays for the day (no time slicing yet).

    Assumes filenames:
      YYYYMMDD_u_eve.nc
      YYYYMMDD_v_eve.nc
      YYYYMMDD_q_eve.nc
      YYYYMMDD_t_eve.nc
      YYYYMMDD_lnsp_eve.nc
    """
    in_dir = Path(in_dir)
    fn_u = in_dir / f"{date_str}_u_eve.nc"
    fn_v = in_dir / f"{date_str}_v_eve.nc"
    fn_q = in_dir / f"{date_str}_q_eve.nc"
    fn_t = in_dir / f"{date_str}_t_eve.nc"
    fn_p = in_dir / f"{date_str}_lnsp_eve.nc"

    ds_u = xr.open_dataset(fn_u)
    ds_v = xr.open_dataset(fn_v)
    ds_q = xr.open_dataset(fn_q)
    ds_t = xr.open_dataset(fn_t)
    ds_p = xr.open_dataset(fn_p)

    u = ds_u[list(ds_u.data_vars)[0]]
    v = ds_v[list(ds_v.data_vars)[0]]
    q = ds_q[list(ds_q.data_vars)[0]]
    T = ds_t[list(ds_t.data_vars)[0]]
    lnsp = ds_p[list(ds_p.data_vars)[0]]

    return u, v, q, T, lnsp


def load_orog(orog_path: str | Path):
    """
    Load orography from a geopotential file and convert to metres.

    Expects variable 'z' with dims (valid_time, latitude, longitude)
    or (latitude, longitude). If multiple valid_time slices exist, the
    first one is used (they should be identical for orography).
    """
    log(f"Loading orography from {orog_path}", "INFO")
    ds = xr.open_dataset(orog_path)
    if "z" not in ds.data_vars:
        raise KeyError(f"'z' variable not found in {orog_path}")

    z = ds["z"]

    # Drop valid_time if present (we just need one snapshot)
    if "valid_time" in z.dims:
        z = z.isel(valid_time=0, drop=True)

    if "latitude" not in z.dims or "longitude" not in z.dims:
        raise ValueError("Orography z must have latitude and longitude dimensions.")

    orog = (z / G).rename("orog")
    orog.attrs.update(
        {
            "units": "m",
            "long_name": "Surface height above sea level derived from geopotential",
        }
    )

    log(
        f"Orography loaded: lat={orog.sizes.get('latitude')}, "
        f"lon={orog.sizes.get('longitude')}",
        "INFO",
    )
    return orog


# -------------------------------------------------------------------
# Hybrid reconstruction (pressure thickness + mid-level pressure)
# -------------------------------------------------------------------
def build_dp_and_pmid(ps, a, b, level_coord):
    """
    ps: (time, latitude, longitude) [Pa]
    a,b: (half_level,) length = nlev + 1
    level_coord: DataArray of model levels (length = nlev)

    Returns:
      dp, p_mid with dims (time, level, latitude, longitude)

    Safety:
      - Enforces that len(half_level) == len(level) + 1
      - dp is guaranteed to have the same sign everywhere (dp >= 0),
        independent of vertical orientation.
    """
    if ps.ndim != 3 or "time" not in ps.dims:
        raise ValueError("ps must have dims (time, latitude, longitude).")

    nlev = level_coord.size
    if a.size != nlev + 1 or b.size != nlev + 1:
        raise ValueError(
            f"Hybrid coefficients must have length nlev+1: "
            f"len(a)={a.size}, len(b)={b.size}, nlev={nlev}"
        )

    p_half = a + b * ps  # (time, half_level, lat, lon)

    p0 = p_half.isel(half_level=slice(0, -1))
    p1 = p_half.isel(half_level=slice(1, None))

    # Lower (higher p) and upper (lower p) half-levels
    p_lower = xr.where(p0 > p1, p0, p1)
    p_upper = xr.where(p0 > p1, p1, p0)

    dp = (p_lower - p_upper).rename({"half_level": "level"})
    p_mid = (0.5 * (p_lower + p_upper)).rename({"half_level": "level"})

    dp = dp.assign_coords(level=level_coord).transpose("time", "level", "latitude", "longitude")
    p_mid = p_mid.assign_coords(level=level_coord).transpose("time", "level", "latitude", "longitude")

    dp.name = "dp"
    p_mid.name = "p_mid"
    return dp, p_mid


# -------------------------------------------------------------------
# 0°C isotherm height: Numba per-column computation
# -------------------------------------------------------------------
@nb.njit(fastmath=True)
def z0C_from_column(ps, T_prof, q_prof, orog):
    """
    Compute height (m) of the 0°C isotherm above sea level in a single column.

    We only search for T=0°C in levels where mid-level pressure p_mid > P_SEARCH_MIN
    (default 100 hPa), to avoid spurious crossings in the very upper model levels.

    Returns
    -------
    z0 : float
        Height (m) of the 0°C isotherm above sea level.
    flag : int8
        0 = crossing found by interpolation within the column.
        1 = no crossing; entire usable column ≤ 0°C; z0C clipped to terrain (z0C = orog).
    """
    nlev = T_prof.shape[0]

    if A_COEF.shape[0] != B_COEF.shape[0]:
        return np.nan, np.int8(0)
    n_half = A_COEF.shape[0]
    if n_half != nlev + 1:
        return np.nan, np.int8(0)

    # Half-level pressures for this column
    p_half = np.empty(n_half, dtype=np.float64)
    for k in range(n_half):
        p_half[k] = A_COEF[k] + B_COEF[k] * ps

    p_mid = np.empty(nlev, dtype=np.float64)
    dz = np.empty(nlev, dtype=np.float64)

    for k in range(nlev):
        p0 = p_half[k]
        p1 = p_half[k + 1]
        p_mid[k] = 0.5 * (p0 + p1)

        T_k = T_prof[k]
        q_k = q_prof[k]

        if not (np.isfinite(T_k) and np.isfinite(q_k)):
            dz[k] = 0.0
            continue

        Tv_k = T_k * (1.0 + 0.61 * q_k)
        if Tv_k <= 0.0:
            dz[k] = 0.0
            continue

        if p0 > p1:
            p_lower = p0
            p_upper = p1
        else:
            p_lower = p1
            p_upper = p0

        if p_upper <= 0.0:
            dz[k] = 0.0
            continue

        dlogp = np.log(p_lower / p_upper)
        if dlogp <= 0.0:
            dz[k] = 0.0
            continue

        dz[k] = (R_D * Tv_k / G) * dlogp

    # Sort layers by pressure (bottom to top: highest p to lowest p)
    idx = np.argsort(p_mid)[::-1]

    # Restrict to "usable" range of mid-level pressures: p_mid > P_SEARCH_MIN
    m = 0
    for k in range(nlev):
        p_mid_k = p_mid[idx[k]]
        if p_mid_k > P_SEARCH_MIN:
            m += 1
        else:
            break

    if m < 2:
        # Not enough usable levels to say anything sensible
        return np.nan, np.int8(0)

    T_sorted = np.empty(m, dtype=np.float64)
    dz_sorted = np.empty(m, dtype=np.float64)
    for k in range(m):
        kk = idx[k]
        T_sorted[k] = T_prof[kk]
        dz_sorted[k] = dz[kk]

    # Build height profile: z at full-level midpoints above surface
    z_prof = np.empty(m, dtype=np.float64)
    cum = 0.0
    for k in range(m):
        cum += dz_sorted[k]
        z_prof[k] = orog + (cum - 0.5 * dz_sorted[k])

    # 1) Try to find a zero crossing by interpolation within the usable column
    for k in range(m - 1):
        T1 = T_sorted[k]
        T2 = T_sorted[k + 1]

        if not (np.isfinite(T1) and np.isfinite(T2)):
            continue

        val1 = T1 - ZERO_C
        val2 = T2 - ZERO_C

        # Exact hit at level k
        if val1 == 0.0:
            zc = z_prof[k]
            # Sanity cap: if somehow above 25 km, treat as invalid
            if zc > orog + 25000.0:
                return np.nan, np.int8(0)
            return zc, np.int8(0)

        # Sign change between levels k and k+1
        if val1 * val2 < 0.0:
            z1 = z_prof[k]
            z2 = z_prof[k + 1]
            if not np.isfinite(z1) or not np.isfinite(z2) or z2 == z1:
                return np.nan, np.int8(0)
            frac = (ZERO_C - T1) / (T2 - T1)
            zc = z1 + frac * (z2 - z1)
            # Sanity cap
            if zc > orog + 25000.0:
                return np.nan, np.int8(0)
            return zc, np.int8(0)

    # 2) No crossing within the usable column.
    #    If entire usable column is ≤ 0°C, assume 0°C lies below the lowest model level;
    #    clip to terrain height.
    any_above = False
    any_below = False
    for k in range(m):
        Tk = T_sorted[k]
        if not np.isfinite(Tk):
            continue
        if Tk > ZERO_C:
            any_above = True
        if Tk < ZERO_C:
            any_below = True

    if (not any_above) and any_below:
        return orog, np.int8(1)

    # Other configurations (e.g. column entirely warm within p_mid > P_SEARCH_MIN) -> no solution
    return np.nan, np.int8(0)


# -------------------------------------------------------------------
# T(500 hPa) from a column: Numba per-column computation
# -------------------------------------------------------------------
@nb.njit(fastmath=True)
def t500_from_column(p_mid_prof, T_prof):
    """
    Compute temperature at 500 hPa in a single column by log-linear
    interpolation in pressure between the two mid-levels bracketing 500 hPa.

    Returns NaN if 500 hPa lies outside the pressure range of the column
    or if insufficient valid levels exist.
    """
    nlev = p_mid_prof.shape[0]
    # Sort by pressure bottom→top (highest p to lowest p)
    idx = np.argsort(p_mid_prof)[::-1]

    target_p = P_T500
    found = False
    t_out = np.nan

    for k in range(nlev - 1):
        i1 = idx[k]
        i2 = idx[k + 1]
        p1 = p_mid_prof[i1]
        p2 = p_mid_prof[i2]
        T1 = T_prof[i1]
        T2 = T_prof[i2]

        if not (np.isfinite(p1) and np.isfinite(p2) and np.isfinite(T1) and np.isfinite(T2)):
            continue

        # Ensure p1 is the higher pressure (bottom) level
        if p2 > p1:
            ptmp = p1
            p1 = p2
            p2 = ptmp
            Ttmp = T1
            T1 = T2
            T2 = Ttmp

        # Check if 500 hPa lies between p1 and p2
        if (p1 >= target_p) and (p2 <= target_p):
            if p1 == p2:
                t_out = T1
            else:
                ln_p1 = np.log(p1)
                ln_p2 = np.log(p2)
                ln_pt = np.log(target_p)
                frac = (ln_pt - ln_p1) / (ln_p2 - ln_p1)
                t_out = T1 + frac * (T2 - T1)
            found = True
            break

    if not found:
        return np.nan
    return t_out


# -------------------------------------------------------------------
# Pure-Python debug version of the column function (for one column)
# -------------------------------------------------------------------
def z0C_from_column_py(ps, T_prof, q_prof, orog, col_label=""):
    """
    Pure-Python debug version of z0C_from_column, with verbose logging.

    Returns only z0C, not the flag, and is used on a single column
    when DEBUG is True.
    """
    nlev = T_prof.shape[0]

    log(f"[z0C_debug {col_label}] nlev={nlev}, n_half={A_COEF.shape[0]}", "DEBUG")

    if A_COEF.shape[0] != B_COEF.shape[0]:
        log(f"[z0C_debug {col_label}] A_COEF and B_COEF length mismatch", "DEBUG")
        return np.nan
    n_half = A_COEF.shape[0]
    if n_half != nlev + 1:
        log(f"[z0C_debug {col_label}] n_half != nlev+1 ({n_half} vs {nlev+1})", "DEBUG")
        return np.nan

    # Half-level pressures
    p_half = np.empty(n_half, dtype=np.float64)
    for k in range(n_half):
        p_half[k] = A_COEF[k] + B_COEF[k] * ps

    p_mid = np.empty(nlev, dtype=np.float64)
    dz = np.empty(nlev, dtype=np.float64)

    for k in range(nlev):
        p0 = p_half[k]
        p1 = p_half[k + 1]
        p_mid[k] = 0.5 * (p0 + p1)

        T_k = T_prof[k]
        q_k = q_prof[k]

        if not (np.isfinite(T_k) and np.isfinite(q_k)):
            dz[k] = 0.0
            continue

        Tv_k = T_k * (1.0 + 0.61 * q_k)
        if Tv_k <= 0.0:
            dz[k] = 0.0
            continue

        if p0 > p1:
            p_lower = p0
            p_upper = p1
        else:
            p_lower = p1
            p_upper = p0

        if p_upper <= 0.0:
            dz[k] = 0.0
            continue

        dlogp = np.log(p_lower / p_upper)
        if dlogp <= 0.0:
            dz[k] = 0.0
            continue

        dz[k] = (R_D * Tv_k / G) * dlogp

    # Sort by pressure bottom→top
    idx = np.argsort(p_mid)[::-1]
    p_mid_sorted = p_mid[idx]

    # Restrict to p_mid > P_SEARCH_MIN
    mask = p_mid_sorted > P_SEARCH_MIN
    m = int(mask.sum())

    log(
        f"[z0C_debug {col_label}] p_mid_sorted (usable): "
        f"min={(p_mid_sorted[mask].min() if m>0 else np.nan):.1f}, "
        f"max={(p_mid_sorted[mask].max() if m>0 else np.nan):.1f}",
        "DEBUG",
    )

    if m < 2:
        log(f"[z0C_debug {col_label}] fewer than 2 usable levels (p_mid > {P_SEARCH_MIN} Pa)", "DEBUG")
        return np.nan

    T_sorted = T_prof[idx][mask].astype(np.float64)
    dz_sorted = dz[idx][mask].astype(np.float64)

    log(
        f"[z0C_debug {col_label}] T_sorted (usable): "
        f"min={np.nanmin(T_sorted):.2f}, max={np.nanmax(T_sorted):.2f}",
        "DEBUG",
    )

    # Build z profile
    z_prof = np.empty(m, dtype=np.float64)
    cum = 0.0
    for k in range(m):
        cum += dz_sorted[k]
        z_prof[k] = orog + (cum - 0.5 * dz_sorted[k])

    # Crossing search within usable range
    for k in range(m - 1):
        T1 = T_sorted[k]
        T2 = T_sorted[k + 1]
        if not (np.isfinite(T1) and np.isfinite(T2)):
            continue
        val1 = T1 - ZERO_C
        val2 = T2 - ZERO_C
        if val1 == 0.0:
            zc = z_prof[k]
            log(
                f"[z0C_debug {col_label}] exact 0°C at level {k}: "
                f"T1={T1:.2f}K, z={zc:.1f}m",
                "DEBUG",
            )
            return zc
        if val1 * val2 < 0.0:
            z1 = z_prof[k]
            z2 = z_prof[k + 1]
            if not np.isfinite(z1) or not np.isfinite(z2) or z2 == z1:
                log(f"[z0C_debug {col_label}] bad z values for crossing", "DEBUG")
                return np.nan
            frac = (ZERO_C - T1) / (T2 - T1)
            zc = z1 + frac * (z2 - z1)
            log(
                f"[z0C_debug {col_label}] crossing between levels {k}->{k+1}: "
                f"T1={T1:.2f}K, T2={T2:.2f}K, z1={z1:.1f}m, z2={z2:.1f}m, z0C={zc:.1f}m",
                "DEBUG",
            )
            return zc

    # No crossing; check for "entire usable column ≤ 0°C" and clip to terrain
    any_above = False
    any_below = False
    for k in range(m):
        Tk = T_sorted[k]
        if not np.isfinite(Tk):
            continue
        if Tk > ZERO_C:
            any_above = True
        if Tk < ZERO_C:
            any_below = True

    if (not any_above) and any_below:
        log(
            f"[z0C_debug {col_label}] entire usable column ≤0°C; "
            f"clipping z0C to terrain (orog={orog:.1f}m)",
            "DEBUG",
        )
        return orog

    log(f"[z0C_debug {col_label}] no T=0°C solution found within usable range", "DEBUG")
    return np.nan


def compute_zeroC_height_field(ps, T, q, orog):
    """
    Compute 0°C isotherm height and method flag for the full 4D field.

    Returns
    -------
    z0C : xr.DataArray
        Height of 0°C isotherm (m), dims (time, latitude, longitude).
    z0C_flag : xr.DataArray
        0 = interpolation within column, 1 = clipped to terrain.
    """
    if A_COEF.size == 0 or B_COEF.size == 0:
        raise RuntimeError("Hybrid coefficients A_COEF/B_COEF not initialised. Call load_ab() first.")

    log("Computing 0°C isotherm height field", "DEBUG")
    z0C, z0C_flag = xr.apply_ufunc(
        z0C_from_column,
        ps,
        T,
        q,
        orog,
        input_core_dims=[[], ["level"], ["level"], []],
        output_core_dims=[[], []],
        vectorize=True,
        dask="parallelized",
        output_dtypes=[np.float32, np.int8],
    )

    z0C.name = "z0C"
    z0C.attrs["units"] = "m"
    z0C.attrs["long_name"] = "Height of 0°C isotherm above sea level"

    z0C_flag.name = "z0C_flag"
    z0C_flag.attrs["long_name"] = (
        "0°C isotherm method flag (0=interpolation within p_mid>100hPa, 1=clipped to terrain)"
    )

    return z0C, z0C_flag


# -------------------------------------------------------------------
# Per-day compute: return ivt_u, ivt_v, ivt, z0C, z0C_flag, Tmean_500_300, T500
# -------------------------------------------------------------------
def compute_ivt_day(
    date_str: str,
    in_dir: str | Path,
    a,
    b,
    pthresh: float,
    orog: xr.DataArray,
):
    """
    Compute hourly IVT components, IVT magnitude, 0°C isotherm height,
    mass-weighted mean T(500–300 hPa), and T(500 hPa) for one day.

    Returns
    -------
    ivt_u, ivt_v, ivt, z0C, z0C_flag, Tmean_500_300, T500 : xr.DataArray
        Each has dims (time, latitude, longitude).
        IVT units: kg m-1 s-1
        z0C units: m
        Temperatures: K
    """
    u, v, q, T, lnsp = open_day_vars(date_str, in_dir)

    day0, day1 = day_bounds(date_str)

    def sel_day(da):
        return da.sel(time=slice(day0, day1 - pd.Timedelta(nanoseconds=1)))

    u = sel_day(u)
    v = sel_day(v)
    q = sel_day(q)
    T = sel_day(T)
    lnsp = sel_day(lnsp)

    if u.sizes.get("time", 0) == 0:
        raise ValueError("No timesteps in file match date_str after time-slicing")

    # Ensure time coords match (prevents silent misalignment)
    if not (
        u.time.identical(v.time)
        and u.time.identical(q.time)
        and u.time.identical(T.time)
        and u.time.identical(lnsp.time)
    ):
        raise ValueError("Time coordinates differ between variables")

    ps = xr.apply_ufunc(np.exp, lnsp)

    # Hybrid pressure thickness and mid-pressure for diagnostics
    dp_full, p_mid = build_dp_and_pmid(ps, a, b, u["level"])

    # Optional vertical mask by mid-level pressure (IVT ONLY)
    dp_ivt = dp_full
    if pthresh and pthresh > 0:
        dp_ivt = dp_ivt.where(p_mid <= pthresh, 0.0)

    # Ensure ordering for IVT computation
    dp_ivt = dp_ivt.transpose("time", "level", "latitude", "longitude")
    u = u.transpose("time", "level", "latitude", "longitude")
    v = v.transpose("time", "level", "latitude", "longitude")
    q = q.transpose("time", "level", "latitude", "longitude")
    T = T.transpose("time", "level", "latitude", "longitude")
    # p_mid and dp_full are already in (time, level, lat, lon) from build_dp_and_pmid

    # Subset global orography to the regional model domain
    try:
        orog_reg = orog.sel(
            latitude=u.latitude,
            longitude=u.longitude,
        )
    except Exception as e:
        log(f"Failed to subset orography to model grid for {date_str}: {e}", "ERROR")
        raise

    if (
        orog_reg.sizes["latitude"] != u.sizes["latitude"]
        or orog_reg.sizes["longitude"] != u.sizes["longitude"]
    ):
        log(
            f"Orography subset shape mismatch: "
            f"orog_reg(lat,lon)=({orog_reg.sizes['latitude']},{orog_reg.sizes['longitude']}), "
            f"u(lat,lon)=({u.sizes['latitude']},{u.sizes['longitude']})",
            "ERROR",
        )
        raise ValueError("Orography subset does not match model grid shape")

    # DEBUG: inspect a single column in detail (time=0, central lat/lon)
    if DEBUG:
        try:
            t0 = 0
            j0 = u.sizes["latitude"] // 2
            i0 = u.sizes["longitude"] // 2

            ps0 = float(ps.isel(time=t0, latitude=j0, longitude=i0).values)
            T0 = T.isel(time=t0, latitude=j0, longitude=i0).values
            q0 = q.isel(time=t0, latitude=j0, longitude=i0).values
            orog0 = float(orog_reg.isel(latitude=j0, longitude=i0).values)

            log(
                f"{date_str} debug column (t={t0}, j={j0}, i={i0}): "
                f"ps={ps0:.1f} Pa, T(min,max)=({np.nanmin(T0):.2f},{np.nanmax(T0):.2f}) K, "
                f"q(min,max)=({np.nanmin(q0):.4f},{np.nanmax(q0):.4f}), orog={orog0:.1f} m",
                "DEBUG",
            )

            z0C_debug = z0C_from_column_py(ps0, T0, q0, orog0, col_label=f"{date_str} t{t0} j{j0} i{i0}")
            log(f"{date_str} debug column z0C_py={z0C_debug}", "DEBUG")
        except Exception as e:
            log(f"{date_str} debug column computation failed (non-fatal): {e}", "WARN")

    # 0°C isotherm height and flag (uses full column, with search limited to p_mid > P_SEARCH_MIN)
    z0C, z0C_flag = compute_zeroC_height_field(ps, T, q, orog_reg)
    z0C = z0C.transpose("time", "latitude", "longitude")
    z0C_flag = z0C_flag.transpose("time", "latitude", "longitude")

    # Mass-weighted mean temperature between 500–300 hPa (using dp_full as mass proxy)
    layer_mask = (p_mid <= P_BOTTOM_500_300) & (p_mid >= P_TOP_500_300)
    dp_layer = dp_full.where(layer_mask)
    T_layer = T.where(layer_mask)

    Tdp_sum = (T_layer * dp_layer).sum("level")
    dp_sum = dp_layer.sum("level")
    Tmean_500_300 = (Tdp_sum / dp_sum).where(dp_sum > 0)

    Tmean_500_300 = Tmean_500_300.transpose("time", "latitude", "longitude").astype(np.float32)
    Tmean_500_300.name = "Tmean_500_300"
    Tmean_500_300.attrs = {
        "units": "K",
        "long_name": "Mass-weighted mean air temperature between 500–300 hPa",
    }

    # Temperature at 500 hPa via log-linear interpolation in pressure
    T500 = xr.apply_ufunc(
        t500_from_column,
        p_mid,
        T,
        input_core_dims=[["level"], ["level"]],
        output_core_dims=[[]],
        vectorize=True,
        dask="parallelized",
        output_dtypes=[np.float32],
    )
    T500 = T500.transpose("time", "latitude", "longitude").astype(np.float32)
    T500.name = "T500"
    T500.attrs = {
        "units": "K",
        "long_name": "Air temperature at 500 hPa (log-linear in pressure)",
    }

    # IVT components (Numba) – using dp_ivt (possibly vertically masked)
    ivt_u_np = ivt_u_4d(
        u.values.astype(np.float32),
        q.values.astype(np.float32),
        dp_ivt.values.astype(np.float32),
    )

    ivt_v_np = ivt_v_4d(
        v.values.astype(np.float32),
        q.values.astype(np.float32),
        dp_ivt.values.astype(np.float32),
    )

    ivt_mag_np = np.hypot(ivt_u_np, ivt_v_np).astype(np.float32)

    coords = {"time": u.time, "latitude": u.latitude, "longitude": u.longitude}

    ivt_u = xr.DataArray(
        ivt_u_np.astype(np.float32),
        dims=("time", "latitude", "longitude"),
        coords=coords,
        name="ivt_u",
        attrs={"units": "kg m-1 s-1", "long_name": "Integrated water vapour transport (zonal, eastward)"},
    )

    ivt_v = xr.DataArray(
        ivt_v_np.astype(np.float32),
        dims=("time", "latitude", "longitude"),
        coords=coords,
        name="ivt_v",
        attrs={"units": "kg m-1 s-1", "long_name": "Integrated water vapour transport (meridional, northward)"},
    )

    ivt = xr.DataArray(
        ivt_mag_np.astype(np.float32),
        dims=("time", "latitude", "longitude"),
        coords=coords,
        name="ivt",
        attrs={"units": "kg m-1 s-1", "long_name": "Integrated water vapour transport magnitude"},
    )

    # Daily stats
    try:
        z0C_min = float(z0C.min(skipna=True).values)
        z0C_max = float(z0C.max(skipna=True).values)
        z0C_nans = int(np.isnan(z0C.values).sum())
        z0C_total = int(z0C.size)
        n_clipped = int((z0C_flag.values == 1).sum())

        ivt_min = float(ivt.min(skipna=True).values)
        ivt_max = float(ivt.max(skipna=True).values)

        log(
            f"{date_str}: z0C min={z0C_min:.1f} m, max={z0C_max:.1f} m, "
            f"NaNs={z0C_nans}/{z0C_total}, clipped_to_terrain={n_clipped}; "
            f"IVT | min={ivt_min:.1f}, max={ivt_max:.1f} kg m-1 s-1",
            "DEBUG",
        )
    except Exception as e:
        log(f"{date_str}: failed to compute daily stats (non-fatal): {e}", "WARN")

    return ivt_u, ivt_v, ivt, z0C, z0C_flag, Tmean_500_300, T500


# -------------------------------------------------------------------
# Annual driver: preallocate full hourly year, fill, write one annual Dataset
# -------------------------------------------------------------------
def process_year(
    year: int,
    in_dir: str | Path,
    out_dir: str | Path,
    a,
    b,
    pthresh: float,
    orog: xr.DataArray,
    compress_level: int = 4,
    skip_missing: bool = True,
):
    out_dir = Path(out_dir)
    out_dir.mkdir(exist_ok=True, parents=True)

    log(f"Processing year {year}", "INFO")

    full_time = pd.date_range(f"{year}-01-01 00:00:00", f"{year}-12-31 23:00:00", freq="h")
    days = pd.date_range(f"{year}-01-01", f"{year}-12-31", freq="D")

    tmpl = None
    first_ok_day = None
    first_err = None

    log("Scanning for first valid template day", "INFO")
    for d in days:
        ds = d.strftime("%Y%m%d")
        try:
            tmpl = compute_ivt_day(ds, in_dir, a, b, pthresh, orog)
            first_ok_day = ds
            log(f"Template day found: {ds}", "INFO")
            break
        except Exception as e:
            first_err = e
            log(f"Template day candidate {ds} failed: {e}", "DEBUG")
            if not skip_missing:
                raise

    if tmpl is None:
        raise RuntimeError(
            f"No valid day found in year={year}; cannot determine lat/lon grid. "
            f"Last error: {first_err}"
        )

    (
        ivt_u_t,
        ivt_v_t,
        ivt_t,
        z0C_t,
        z0C_flag_t,
        Tmean_500_300_t,
        T500_t,
    ) = tmpl

    lat = ivt_t["latitude"]
    lon = ivt_t["longitude"]

    shape = (full_time.size, lat.size, lon.size)
    coords = {"time": full_time, "latitude": lat, "longitude": lon}

    ivt_u_year = xr.DataArray(
        np.full(shape, np.nan, dtype=np.float32),
        dims=("time", "latitude", "longitude"),
        coords=coords,
        name="ivt_u",
        attrs={"units": "kg m-1 s-1", "long_name": "Integrated water vapour transport (zonal, eastward)"},
    )
    ivt_v_year = xr.DataArray(
        np.full(shape, np.nan, dtype=np.float32),
        dims=("time", "latitude", "longitude"),
        coords=coords,
        name="ivt_v",
        attrs={"units": "kg m-1 s-1", "long_name": "Integrated water vapour transport (meridional, northward)"},
    )
    ivt_year = xr.DataArray(
        np.full(shape, np.nan, dtype=np.float32),
        dims=("time", "latitude", "longitude"),
        coords=coords,
        name="ivt",
        attrs={"units": "kg m-1 s-1", "long_name": "Integrated water vapour transport magnitude"},
    )
    z0C_year = xr.DataArray(
        np.full(shape, np.nan, dtype=np.float32),
        dims=("time", "latitude", "longitude"),
        coords=coords,
        name="z0C",
        attrs={"units": "m", "long_name": "Height of 0°C isotherm above sea level"},
    )
    z0C_flag_year = xr.DataArray(
        np.full(shape, -1, dtype=np.int8),
        dims=("time", "latitude", "longitude"),
        coords=coords,
        name="z0C_flag",
        attrs={
            "long_name": "0°C isotherm method flag (0=interpolation, 1=clipped to terrain, -1=missing)",
        },
    )
    Tmean_500_300_year = xr.DataArray(
        np.full(shape, np.nan, dtype=np.float32),
        dims=("time", "latitude", "longitude"),
        coords=coords,
        name="Tmean_500_300",
        attrs={
            "units": "K",
            "long_name": "Mass-weighted mean air temperature between 500–300 hPa",
        },
    )
    T500_year = xr.DataArray(
        np.full(shape, np.nan, dtype=np.float32),
        dims=("time", "latitude", "longitude"),
        coords=coords,
        name="T500",
        attrs={
            "units": "K",
            "long_name": "Air temperature at 500 hPa (log-linear in pressure)",
        },
    )

    # Check the grid!
    def check_grid(da, lat_ref, lon_ref, varname=""):
        if (da.sizes["latitude"] != lat_ref.size) or (da.sizes["longitude"] != lon_ref.size):
            raise ValueError(f"Lat/Lon grid size differs from template day for {varname}")
        if (
            not np.allclose(da.latitude.values, lat_ref.values, rtol=1e-6, atol=1e-6)
            or not np.allclose(da.longitude.values, lon_ref.values, rtol=1e-6, atol=1e-6)
        ):
            raise ValueError(f"Lat/Lon coordinates differ from template day for {varname}")

    check_grid(ivt_t, lat, lon, "ivt")
    check_grid(ivt_u_t, lat, lon, "ivt_u")
    check_grid(ivt_v_t, lat, lon, "ivt_v")
    check_grid(z0C_t, lat, lon, "z0C")
    check_grid(z0C_flag_t, lat, lon, "z0C_flag")
    check_grid(Tmean_500_300_t, lat, lon, "Tmean_500_300")
    check_grid(T500_t, lat, lon, "T500")

    ivt_u_year.loc[dict(time=ivt_u_t.time)] = ivt_u_t.astype(np.float32)
    ivt_v_year.loc[dict(time=ivt_v_t.time)] = ivt_v_t.astype(np.float32)
    ivt_year.loc[dict(time=ivt_t.time)] = ivt_t.astype(np.float32)
    z0C_year.loc[dict(time=z0C_t.time)] = z0C_t.astype(np.float32)
    z0C_flag_year.loc[dict(time=z0C_flag_t.time)] = z0C_flag_t.astype(np.int8)
    Tmean_500_300_year.loc[dict(time=Tmean_500_300_t.time)] = Tmean_500_300_t.astype(np.float32)
    T500_year.loc[dict(time=T500_t.time)] = T500_t.astype(np.float32)

    n_ok = 1
    n_bad = 0
    log(f"[OK] {first_ok_day}  n={ivt_t.sizes['time']:02d}  (template/grid)", "INFO")

    for d in days:
        ds = d.strftime("%Y%m%d")
        if ds == first_ok_day:
            continue

        try:
            (
                ivt_u_d,
                ivt_v_d,
                ivt_d,
                z0C_d,
                z0C_flag_d,
                Tmean_500_300_d,
                T500_d,
            ) = compute_ivt_day(ds, in_dir, a, b, pthresh, orog)

            check_grid(ivt_d, lat, lon, "ivt")
            check_grid(ivt_u_d, lat, lon, "ivt_u")
            check_grid(ivt_v_d, lat, lon, "ivt_v")
            check_grid(z0C_d, lat, lon, "z0C")
            check_grid(z0C_flag_d, lat, lon, "z0C_flag")
            check_grid(Tmean_500_300_d, lat, lon, "Tmean_500_300")
            check_grid(T500_d, lat, lon, "T500")

            ivt_u_year.loc[dict(time=ivt_u_d.time)] = ivt_u_d.astype(np.float32)
            ivt_v_year.loc[dict(time=ivt_v_d.time)] = ivt_v_d.astype(np.float32)
            ivt_year.loc[dict(time=ivt_d.time)] = ivt_d.astype(np.float32)
            z0C_year.loc[dict(time=z0C_d.time)] = z0C_d.astype(np.float32)
            z0C_flag_year.loc[dict(time=z0C_flag_d.time)] = z0C_flag_d.astype(np.int8)
            Tmean_500_300_year.loc[dict(time=Tmean_500_300_d.time)] = Tmean_500_300_d.astype(np.float32)
            T500_year.loc[dict(time=T500_d.time)] = T500_d.astype(np.float32)

            n_ok += 1
            log(f"[OK] {ds}  n={ivt_d.sizes['time']:02d}", "INFO")

        except Exception as e:
            n_bad += 1
            if skip_missing:
                log(f"[MISS] {ds}: {e}  (leaving NaNs for these hours)", "WARN")
                continue
            log(f"[FAIL] {ds}: {e}", "ERROR")
            raise

    ds_out = xr.Dataset(
        data_vars={
            "ivt": ivt_year,
            "ivt_u": ivt_u_year,
            "ivt_v": ivt_v_year,
            "z0C": z0C_year,
            "z0C_flag": z0C_flag_year,
            "Tmean_500_300": Tmean_500_300_year,
            "T500": T500_year,
        },
        coords=coords,
        attrs={},
    )

    hours_with_any_nan = int(np.isnan(ds_out["ivt"].values).any(axis=(1, 2)).sum())
    ds_out.attrs.update(
        {
            "definition": "|IVT| = sqrt( (1/g ∫ q u dp)^2 + (1/g ∫ q v dp)^2 )",
            "pthresh_Pa": float(pthresh) if (pthresh and pthresh > 0) else np.nan,
            "source": (
                "Computed from u, v, q, t, lnsp daily files using hybrid A/B coefficients "
                "and global orography subset to the ERA5-ML domain; "
                "0°C isotherm height via hypsometric reconstruction with search restricted "
                "to p_mid > 100 hPa and clipped to terrain where the atmospheric column is "
                "entirely ≤0°C in that pressure range. "
                "Mass-weighted mean air temperature between 500–300 hPa and temperature at 500 hPa "
                "computed from mid-level pressures and temperatures."
            ),
            "year": int(year),
            "days_ok": int(n_ok),
            "days_missing_or_failed": int(n_bad),
            "hours_total": int(full_time.size),
            "hours_with_any_NaN_in_ivt": hours_with_any_nan,
            "padding": "Annual file preallocated on complete hourly axis; missing/broken inputs left as NaN.",
        }
    )

    out_fn = out_dir / f"ivt_hourly_{year}.nc"

    chunksizes = (
        min(24, ds_out.sizes["time"]),
        min(90, ds_out.sizes["latitude"]),
        min(180, ds_out.sizes["longitude"]),
    )

    encoding = {
        "ivt": {
            "zlib": True,
            "complevel": int(compress_level),
            "dtype": "float32",
            "_FillValue": np.float32(np.nan),
            "chunksizes": chunksizes,
        },
        "ivt_u": {
            "zlib": True,
            "complevel": int(compress_level),
            "dtype": "float32",
            "_FillValue": np.float32(np.nan),
            "chunksizes": chunksizes,
        },
        "ivt_v": {
            "zlib": True,
            "complevel": int(compress_level),
            "dtype": "float32",
            "_FillValue": np.float32(np.nan),
            "chunksizes": chunksizes,
        },
        "z0C": {
            "zlib": True,
            "complevel": int(compress_level),
            "dtype": "float32",
            "_FillValue": np.float32(np.nan),
            "chunksizes": chunksizes,
        },
        "z0C_flag": {
            "zlib": True,
            "complevel": int(compress_level),
            "dtype": "int8",
            "_FillValue": np.int8(-1),
            "chunksizes": chunksizes,
        },
        "Tmean_500_300": {
            "zlib": True,
            "complevel": int(compress_level),
            "dtype": "float32",
            "_FillValue": np.float32(np.nan),
            "chunksizes": chunksizes,
        },
        "T500": {
            "zlib": True,
            "complevel": int(compress_level),
            "dtype": "float32",
            "_FillValue": np.float32(np.nan),
            "chunksizes": chunksizes,
        },
    }

    log(f"Writing NetCDF to {out_fn}", "INFO")
    ds_out.to_netcdf(out_fn, encoding=encoding)
    log(
        f"[DONE] Wrote annual IVT+0C+Tmetrics: {out_fn}  "
        f"(days_ok={n_ok}, days_missing={n_bad}, hours_with_any_NaN={hours_with_any_nan})",
        "INFO",
    )
    return out_fn


# -------------------------------------------------------------------
# Main
# -------------------------------------------------------------------
def main():
    global DEBUG

    p = argparse.ArgumentParser()
    p.add_argument("--year", type=int, required=True, help="Year to process (run one year per SLURM array task).")
    p.add_argument("--in_dir", required=True)
    p.add_argument("--out_dir", required=True)
    p.add_argument("--ab_file", required=True)
    p.add_argument(
        "--orog_file",
        required=True,
        help="Orography file with surface geopotential 'z' (see Jasmin/inputs/z.nc).",
    )
    p.add_argument(
        "--pthresh",
        type=float,
        default=53000.0,
        help="Pressure threshold (Pa) for vertical mask by mid-level pressure in IVT. 0 disables.",
    )
    p.add_argument("--compress", type=int, default=4, help="NetCDF compression level (0-9). Default 4.")
    p.add_argument(
        "--no-skip-missing",
        action="store_true",
        help="If set, error out if any day is missing/broken. Default: leave NaNs for missing days/hours.",
    )
    p.add_argument(
        "--debug",
        action="store_true",
        help="Enable debug logging (per-day stats, one-column z0C diagnostics).",
    )
    args = p.parse_args()

    DEBUG = args.debug

    log(
        f"Starting IVT+0C+Tmetrics processing for year={args.year}, "
        f"in_dir={args.in_dir}, out_dir={args.out_dir}, debug={DEBUG}",
        "INFO",
    )

    if args.compress < 0 or args.compress > 9:
        raise ValueError("--compress must be between 0 and 9")

    a, b = load_ab(args.ab_file)
    orog = load_orog(args.orog_file)

    process_year(
        year=args.year,
        in_dir=args.in_dir,
        out_dir=args.out_dir,
        a=a,
        b=b,
        pthresh=args.pthresh,
        orog=orog,
        compress_level=args.compress,
        skip_missing=(not args.no_skip_missing),
    )


if __name__ == "__main__":
    main()
