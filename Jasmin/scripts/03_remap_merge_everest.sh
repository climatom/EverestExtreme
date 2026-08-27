#!/bin/bash
# ======================================================================
# 03_remap_merge_everest.sh
#
# Bilinearly interpolate each annual IVT file (step 02) to the single
# Everest grid point, then merge all years into one hourly time series:
#
#     $SYNOPTIC_DIR/ivt_hourly_everest_bilin.nc
#
# This reproduces the two cdo commands recorded in that file's NetCDF
# `history` attribute; they were originally run by hand.  Cheap enough to
# run on a login/sci node (a few minutes).
#
#     cd TC/Jasmin/scripts
#     bash 03_remap_merge_everest.sh
# ======================================================================
set -euo pipefail
source "$(dirname "$0")/../config.sh"

if [ -f /etc/profile.d/modules.sh ]; then . /etc/profile.d/modules.sh; fi
module load jaspy
command -v cdo >/dev/null 2>&1 || { echo "[ERROR] cdo not on PATH"; exit 1; }

mkdir -p "$REMAP_DIR" "$SYNOPTIC_DIR"
per_year=()

for y in $(seq "$YEAR_START" "$YEAR_END"); do
    src="$IVT_YEARLY_DIR/ivt_hourly_${y}.nc"
    dst="$REMAP_DIR/ivt_hourly_${y}_everest.nc"
    [ -f "$src" ] || { echo "[ERROR] missing $src (run step 02 for $y)"; exit 1; }
    echo "[remapbil] $y"
    cdo -s remapbil,"lon=${REMAP_LON}/lat=${REMAP_LAT}" "$src" "$dst"
    per_year+=( "$dst" )
done

out="$SYNOPTIC_DIR/ivt_hourly_everest_bilin.nc"
echo "[mergetime] -> $out"
# -f nc4 -z zip_4 stores one contiguous, zlib-compressed chunk per
# variable (~10 MB) instead of the ~170 MB one-chunk-per-value file a
# plain `cdo mergetime` produces.  Values/coords/attrs are identical.
cdo -O -f nc4 -z zip_4 mergetime "${per_year[@]}" "$out"

echo "[done] $out"
cdo -s sinfon "$out" | head -n 20
