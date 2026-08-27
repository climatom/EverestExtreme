# ======================================================================
# config.sh  --  shared configuration for the Everest IVT reproduction
# pipeline.  Every script in scripts/ sources this file.
#
# EDIT THE TWO LINES MARKED "EDIT ME".  Everything else is derived.
# You can also override any variable from the environment, e.g.
#     WORK_DIR=/scratch/$USER/everest sbatch scripts/02_ivt_z0c.sbatch
# ======================================================================

# --- EDIT ME: where the EverestExtreme project lives on your system -----
export EVEREST_ROOT="${EVEREST_ROOT:-/gws/ssde/j25a/fellowship_storage/EverestExtreme}"

# --- EDIT ME: the ERA5 model-level archive (CEDA/JASMIN default) --------
export ERA5_ML_ARCHIVE="${ERA5_ML_ARCHIVE:-/badc/ecmwf-era5/data/oper/an_ml}"

# ----------------------------------------------------------------------
# Locations inside this package (do not edit)
# ----------------------------------------------------------------------
# Resolve the directory that holds this config.sh, regardless of caller.
if [ -n "${BASH_SOURCE[0]:-}" ]; then
    _cfg="${BASH_SOURCE[0]}"
else
    _cfg="$0"
fi
export JASMIN_DIR="$( cd "$( dirname "$_cfg" )" && pwd )"
export INPUTS_DIR="$JASMIN_DIR/inputs"
# Final products are written straight into the paper repo's data folder:
export SYNOPTIC_DIR="$( cd "$JASMIN_DIR/../data/Synoptic" && pwd )"

# ----------------------------------------------------------------------
# Scratch space for (large, disposable) intermediates
# ----------------------------------------------------------------------
export WORK_DIR="${WORK_DIR:-$EVEREST_ROOT/Data/jasmin_repro}"
# step 01 output (YYYYMMDD_<var>_eve.nc). If you already hold a subset ERA5
# model-level archive, point ERA5ML_DIR at it and skip step 01, e.g.
#   export ERA5ML_DIR=$EVEREST_ROOT/Data/ERA5ML
export ERA5ML_DIR="${ERA5ML_DIR:-$WORK_DIR/era5ml_daily}"
export IVT_YEARLY_DIR="$WORK_DIR/ivt_yearly"    # step 02 output  (ivt_hourly_<YEAR>.nc)
export REMAP_DIR="$WORK_DIR/ivt_everest_point"  # step 03 scratch (per-year remapped files)
export LOG_DIR="$WORK_DIR/logs"

# ----------------------------------------------------------------------
# Bundled static inputs (see inputs/README-inputs.md for provenance)
# ----------------------------------------------------------------------
export COEFS_CSV="$INPUTS_DIR/coefs.csv"                                   # ERA5 L137 hybrid A/B
export OROG_NC="$INPUTS_DIR/z.nc"                                          # surface geopotential
export RGI_ATTRIBUTES_CSV="$INPUTS_DIR/RGI2000-v7.0-G-15_south_asia_east-attributes.csv"
export VQ_CLIM_CSV="$INPUTS_DIR/everest_vq_wsq_profile_1979_2025_m9_10.csv"

# ----------------------------------------------------------------------
# Analysis parameters (these reproduce the published products)
# ----------------------------------------------------------------------
export YEAR_START=1979
export YEAR_END=2025

# Regional domain: lon_min lon_max lat_min lat_max  ("South Asia East" box)
export BOX_LLON=78
export BOX_ULON=103.5
export BOX_LLAT=26
export BOX_ULAT=32

# Everest grid point used for the bilinear remap in step 03
# (values taken verbatim from the published file's cdo history)
export REMAP_LON=86.8406
export REMAP_LAT=27.9952

# Everest point used for the profile / z-score extraction in step 05
export POINT_LON=86.9250
export POINT_LAT=27.9881

# Event centre for step 05 (the point-profile window is +/- 14 days of this)
export EVENT_CENTRE="2025-10-05"

# IVT integration: keep only layers with mid-level pressure <= this (Pa)
export PTHRESH_PA=56600

# Scratch directories are created by the individual scripts as needed.
