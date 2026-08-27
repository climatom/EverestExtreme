#!/bin/bash
#SBATCH --job-name=eve_subset
#SBATCH --time=20:00:00
#SBATCH --mem=16000
#SBATCH --account=ncas_generic
#SBATCH --partition=standard
#SBATCH --qos=standard
#SBATCH -o %x_%A_%a.out
#SBATCH -e %x_%A_%a.err
# ----------------------------------------------------------------------
# Step 01: subset ERA5 model levels to the regional box, one month per
# array task.  Submit AFTER 00_gen_months.sh, using the array range it
# prints, e.g.:
#     cd TC/Jasmin/scripts
#     sbatch --array=0-563 01_subset_era5_ml.sbatch
# ----------------------------------------------------------------------
set -euo pipefail
source ../config.sh
bash "$JASMIN_DIR/scripts/01_subset_era5_ml.sh" "${SLURM_ARRAY_TASK_ID}"
