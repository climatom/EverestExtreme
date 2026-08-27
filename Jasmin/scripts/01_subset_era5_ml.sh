#!/bin/bash -l
# ======================================================================
# 01_subset_era5_ml.sh   MONTH_INDEX
#
# For one month (row MONTH_INDEX, 0-based, of $WORK_DIR/months.txt) read
# the hourly ERA5 model-level files from the CEDA archive, subset each to
# the regional box with cdo, and write one merged file per day+variable:
#
#     $ERA5ML_DIR/YYYYMMDD_<var>_eve.nc      var in {u, v, q, t, lnsp}
#
# Normally launched as a SLURM job array via 01_subset_era5_ml.sbatch,
# but can be run directly for a single month:
#     bash 01_subset_era5_ml.sh 561
#
# Adapted from Code/SubsetML.sh (paths parameterised, orography 'z'
# dropped - it is time-invariant and shipped as inputs/z.nc).
# ======================================================================
set -euo pipefail
IFS=$'\n\t'

source "$(dirname "$0")/../config.sh"

if [ -f /etc/profile.d/modules.sh ]; then . /etc/profile.d/modules.sh; fi
module load jaspy
command -v cdo >/dev/null 2>&1 || { echo "[ERROR] cdo not on PATH"; exit 1; }

idx="${1:?usage: $0 MONTH_INDEX}"
month_file="$WORK_DIR/months.txt"
[ -f "$month_file" ] || { echo "[ERROR] $month_file missing - run 00_gen_months.sh first"; exit 1; }

LLON=$BOX_LLON; ULON=$BOX_ULON; LLAT=$BOX_LLAT; ULAT=$BOX_ULAT

line=$(sed -n "$((idx + 1))p" "$month_file" || true)
[ -n "${line:-}" ] || { echo "[ERROR] no line $((idx + 1)) in $month_file"; exit 1; }
yr=$(echo "$line" | awk '{print $1}')
mon=$(printf "%02d" "$((10#$(echo "$line" | awk '{print $2}')))")
echo "[INFO] month ${yr}-${mon} (idx=$idx)  box: ${LLON},${ULON},${LLAT},${ULAT}"

vars=(u v q t lnsp)
BASE_ROOT="$ERA5_ML_ARCHIVE"
out_root="$ERA5ML_DIR"
mkdir -p "$out_root"

EXPECTED_NTIME=24
MAX_RETRY=2
FORCE_REBUILD="${FORCE_REBUILD:-true}"

log_dir="$LOG_DIR/subset_detail"
mkdir -p "$log_dir"
ERROR_LOG="${log_dir}/errors_${yr}${mon}_idx${idx}.log"
FAILED_LIST="${log_dir}/failed_${yr}${mon}_idx${idx}.txt"

log_error_block() {
    { echo "============================================================"
      echo "[$1] ${yr}-${mon}-$2 var=$3   $(date -Iseconds)  $(hostname)"
      echo "SLURM_ARRAY_TASK_ID=${SLURM_ARRAY_TASK_ID:-N/A}"
      echo "------------------------------------------------------------"
      printf "%s\n\n" "$4"; } >> "$ERROR_LOG"
}

days_in_month() {
    case "$2" in
        01|03|05|07|08|10|12) echo 31 ;;
        04|06|09|11) echo 30 ;;
        02) if (( ($1 % 400 == 0) || ($1 % 4 == 0 && $1 % 100 != 0) )); then echo 29; else echo 28; fi ;;
        *) echo "bad month $2" >&2; return 1 ;;
    esac
}

count_timesteps() {
    local n
    n=$(cdo -s ntime "$1" 2>/dev/null || true)
    [[ "$n" =~ ^[0-9]+$ ]] && { echo "$n"; return; }
    n=$(cdo -s showtimestamp "$1" 2>/dev/null | wc -w | tr -d ' ')
    [[ "$n" =~ ^[0-9]+$ ]] && { echo "$n"; return; }
    echo "-1"
}

ndays=$(days_in_month "$yr" "$mon")
echo "[INFO] ${yr}-${mon} has $ndays days"
t_start=$(date +%s)

for d in $(seq -w 1 "$ndays"); do
    day="$d"

    # CEDA has two on-disk layouts; 2000-2006 used an 'era5.1' rerun tree
    indir=""; filepat=""
    if [ "$yr" -ge 2000 ] && [ "$yr" -le 2006 ]; then
        cand="${BASE_ROOT}/${yr}/era5.1_${yr}_data/${mon}/${day}"
        [ -d "$cand" ] && { indir="$cand"; filepat="ecmwf-era51_oper_an_ml_"; }
    fi
    if [ -z "$indir" ]; then
        cand="${BASE_ROOT}/${yr}/${mon}/${day}"
        [ -d "$cand" ] && { indir="$cand"; filepat="ecmwf-era5_oper_an_ml_"; }
    fi
    if [ -z "$indir" ]; then
        echo "[WARN] ${yr}-${mon}-${day}: no source directory - skipping"
        log_error_block "MISSING_DAY_DIR" "$day" "-" "not found under ${BASE_ROOT}/${yr}/(.|era5.1_${yr}_data)/${mon}/${day}"
        continue
    fi

    for v in "${vars[@]}"; do
        out_merged="${out_root}/${yr}${mon}${day}_${v}_eve.nc"

        if [ "$FORCE_REBUILD" != "true" ] && [ -f "$out_merged" ]; then
            [ "$(count_timesteps "$out_merged")" -eq "$EXPECTED_NTIME" ] && { echo "[SKIP] ${out_merged}"; continue; }
        fi
        rm -f "$out_merged"

        shopt -s nullglob
        files=( "${indir}"/${filepat}${yr}${mon}${day}*${v}.nc )
        shopt -u nullglob
        if [ "${#files[@]}" -eq 0 ]; then
            echo "[WARN] ${yr}-${mon}-${day} ${v}: no source files"
            log_error_block "NO_SOURCE_FILES" "$day" "$v" "pattern ${indir}/${filepat}${yr}${mon}${day}*${v}.nc"
            echo "${yr}-${mon}-${day} ${v}" >> "$FAILED_LIST"
            continue
        fi

        cdo_inputs=()
        for f in "${files[@]}"; do
            cdo_inputs+=( -sellonlatbox,${LLON},${ULON},${LLAT},${ULAT} "$f" )
        done

        attempt=1; ok=false
        while [ "$attempt" -le "$MAX_RETRY" ]; do
            if cdo -O -r -b F32 -f nc4c mergetime "${cdo_inputs[@]}" "$out_merged" 2>>"$ERROR_LOG"; then
                if [ "$(count_timesteps "$out_merged")" -eq "$EXPECTED_NTIME" ]; then
                    echo "[OK]   ${out_merged}"; ok=true; break
                fi
                log_error_block "BAD_NTIME" "$day" "$v" "got $(count_timesteps "$out_merged"), expected $EXPECTED_NTIME"
            else
                log_error_block "CDO_ERROR" "$day" "$v" "cdo mergetime failed (attempt $attempt)"
            fi
            rm -f "$out_merged"; attempt=$((attempt + 1))
        done
        $ok || { echo "[BAD]  ${yr}-${mon}-${day} ${v}"; echo "${yr}-${mon}-${day} ${v}" >> "$FAILED_LIST"; }
    done
done

echo "[INFO] ${yr}-${mon} done in $(( $(date +%s) - t_start )) s"
[ -f "$FAILED_LIST" ] && echo "[INFO] failures listed in $FAILED_LIST" || true
