#!/bin/bash
# ======================================================================
# 00_gen_months.sh
#
# Write the list of (year month) pairs that step 01 iterates over, one
# per line, to $WORK_DIR/months.txt.  Run this once on a login node.
#
#   cd TC/Jasmin/scripts
#   bash 00_gen_months.sh
# ======================================================================
set -euo pipefail
source "$(dirname "$0")/../config.sh"

mkdir -p "$WORK_DIR"
outfile="$WORK_DIR/months.txt"
: > "$outfile"

y=$YEAR_START
m=1
while : ; do
    printf "%04d %02d\n" "$y" "$m" >> "$outfile"
    # stop after December of YEAR_END
    if [ "$y" -eq "$YEAR_END" ] && [ "$m" -eq 12 ]; then
        break
    fi
    m=$((10#$m + 1))
    if [ "$m" -gt 12 ]; then m=1; y=$((y + 1)); fi
done

n=$(wc -l < "$outfile")
echo "Wrote $n month rows to $outfile"
echo "Submit step 01 as:  sbatch --array=0-$((n - 1)) 01_subset_era5_ml.sbatch"
