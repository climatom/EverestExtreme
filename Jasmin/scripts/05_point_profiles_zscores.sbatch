#!/bin/bash
#SBATCH --job-name=eve_point_zscores
#SBATCH --time=02:00:00
#SBATCH --mem=32000
#SBATCH --account=ncas_generic
#SBATCH --partition=standard
#SBATCH --qos=standard
#SBATCH -o %x_%j.out
#SBATCH -e %x_%j.err
# ----------------------------------------------------------------------
# Step 05: Everest-point profiles + v*q z-scores ->
#     $SYNOPTIC_DIR/everest_event_point_profile_{12,24}.nc
#     $SYNOPTIC_DIR/everest_z_scores.nc
#
# Only needs ERA5 daily files within +/-14 days of 2025-10-05, so it can
# run as soon as step 01 has covered Sep-Oct 2025.  Light enough to run
# on a login/sci node instead of via sbatch.
#
#     cd TC/Jasmin/scripts
#     sbatch 05_point_profiles_zscores.sbatch
# ----------------------------------------------------------------------
set -euo pipefail
source ../config.sh
module load jaspy

python -u "$JASMIN_DIR/scripts/05_point_profiles_zscores.py" \
    --daily_dir     "$ERA5ML_DIR" \
    --coefs         "$COEFS_CSV" \
    --clim_csv      "$VQ_CLIM_CSV" \
    --out_dir       "$SYNOPTIC_DIR" \
    --lat           "$POINT_LAT" \
    --lon           "$POINT_LON" \
    --event_centre  "$EVENT_CENTRE" \
    --pad_days      14
