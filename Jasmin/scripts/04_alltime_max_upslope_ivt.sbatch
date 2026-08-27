#!/bin/bash
#SBATCH --job-name=eve_alltime_ivt
#SBATCH --time=08:00:00
#SBATCH --mem=64000
#SBATCH --account=ncas_generic
#SBATCH --partition=standard
#SBATCH --qos=standard
#SBATCH -o %x_%j.out
#SBATCH -e %x_%j.err
# ----------------------------------------------------------------------
# Step 04: all-time max 24 h upslope IVT over glacier cells ->
#     $SYNOPTIC_DIR/ivt_all-time_max_over_glaciers.nc
#
# Needs every ivt_hourly_<YEAR>.nc from step 02.  Memory-hungry (holds
# all glacier-cell hourly series for 1979-2025 in memory).
#
#     cd TC/Jasmin/scripts
#     sbatch 04_alltime_max_upslope_ivt.sbatch
# ----------------------------------------------------------------------
set -euo pipefail
source ../config.sh
module load jaspy

python -u "$JASMIN_DIR/scripts/04_alltime_max_upslope_ivt.py" \
    --ivt_dir     "$IVT_YEARLY_DIR" \
    --orog        "$OROG_NC" \
    --rgi         "$RGI_ATTRIBUTES_CSV" \
    --out         "$SYNOPTIC_DIR/ivt_all-time_max_over_glaciers.nc" \
    --start_year  "$YEAR_START" \
    --end_year    "$YEAR_END" \
    --nhours      24
