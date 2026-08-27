#!/bin/bash
#SBATCH --job-name=eve_ivt_z0c
#SBATCH --time=15:00:00
#SBATCH --mem=16000
#SBATCH --account=ncas_generic
#SBATCH --partition=standard
#SBATCH --qos=standard
#SBATCH -o %x_%A_%a.out
#SBATCH -e %x_%A_%a.err
#SBATCH --array=1979-2025
# ----------------------------------------------------------------------
# Step 02: compute hourly IVT (u,v,magnitude), 0 C isotherm height,
# Tmean(500-300 hPa) and T500 on the native domain grid, one NetCDF per
# year:  $IVT_YEARLY_DIR/ivt_hourly_<YEAR>.nc
#
#     cd TC/Jasmin/scripts
#     sbatch 02_ivt_z0c.sbatch          # runs 1979-2025
#
# Script body: Code/IVT_Z0C.py, de-duplicated (the original file
# contained two identical concatenated copies).
# ----------------------------------------------------------------------
set -euo pipefail
source ../config.sh
module load jaspy
mkdir -p "$IVT_YEARLY_DIR"

python -u "$JASMIN_DIR/scripts/02_ivt_z0c.py" \
    --year        "${SLURM_ARRAY_TASK_ID}" \
    --in_dir      "$ERA5ML_DIR" \
    --out_dir     "$IVT_YEARLY_DIR" \
    --ab_file     "$COEFS_CSV" \
    --orog_file   "$OROG_NC" \
    --pthresh     "$PTHRESH_PA" \
    --compress    4
