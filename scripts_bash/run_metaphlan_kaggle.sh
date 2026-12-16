#!/bin/bash

# ============================================================
# METAPHLAN 4 PROFILING ON KAGGLE - SHOTGUN MAIN COHORT
# Project: PRJNA759642 (42 samples, paired-end)
# ============================================================
# Reads are downloaded from ENA (MD5 verified) one sample at a
# time, while the previous sample is being profiled. For every
# sample two outputs are produced from the same Bowtie2 mapping:
#   - relative abundances           (profiles/)
#   - estimated read counts         (profiles_read_stats/)
# The Bowtie2 mapping files are kept (bowtie2out/) so that the
# samples can be re-profiled without repeating the mapping.
#
# Usage (Kaggle CPU notebook, internet ON):
#   bash run_metaphlan_kaggle_final.sh checkdb
#   bash run_metaphlan_kaggle_final.sh test [SRR]   (default SRR15702626)
#   bash run_metaphlan_kaggle_final.sh all
#   bash run_metaphlan_kaggle_final.sh status
#   bash run_metaphlan_kaggle_final.sh merge
#
# The script is resumable: samples that already have both output
# files (in OUT_DIR, or in PREV_DIR) are skipped.
#
# Optional environment variables:
#   ENV_DIR     MetaPhlAn conda environment   (default /tmp/metaphlan_env)
#   SCRATCH     temporary folder for FASTQ    (default /tmp/shotgun_scratch)
#   OUT_DIR     results folder                (default /kaggle/working/results/metaphlan)
#   DB_DIR      folder with the MetaPhlAn database (Kaggle Dataset)
#   PREV_DIR    results folder of a previous session
#   MAX_HOURS   stop starting new samples after this many hours (default 10.5)
#   NPROC       threads for Bowtie2           (default 4)
#   RUNS_FILE   text file with one SRR per line (default: list below)
# ============================================================
set -eo pipefail

MODE="${1:-}"
TEST_RUN="${2:-SRR15702626}"

ENV_DIR="${ENV_DIR:-/tmp/metaphlan_env}"
SCRATCH="${SCRATCH:-/tmp/shotgun_scratch}"
OUT_DIR="${OUT_DIR:-/kaggle/working/results/metaphlan}"
DB_DIR="${DB_DIR:-/kaggle/input/datasets/davidemaccarrone/metaphlan-vjun23-202403-database/metaphlan_db}"
PREV_DIR="${PREV_DIR:-}"
RUNS_FILE="${RUNS_FILE:-}"

INDEX="mpa_vJun23_CHOCOPhlAnSGB_202403"
NPROC="${NPROC:-4}"
MAX_HOURS="${MAX_HOURS:-10.5}"
MIN_FREE_GB="${MIN_FREE_GB:-6}"
ENA_API="${ENA_API:-https://www.ebi.ac.uk/ena/portal/api/filereport}"

FASTQ_DIR="$SCRATCH/fastq"

RUNS=(
  SRR15702533 SRR15702550 SRR15702565 SRR15702576 SRR15702585 SRR15702586
  SRR15702587 SRR15702588 SRR15702589 SRR15702590 SRR15702591 SRR15702592
  SRR15702593 SRR15702594 SRR15702595 SRR15702596 SRR15702597 SRR15702598
  SRR15702599 SRR15702600 SRR15702601 SRR15702602 SRR15702604 SRR15702606
  SRR15702608 SRR15702610 SRR15702612 SRR15702614 SRR15702616 SRR15702618
  SRR15702620 SRR15702621 SRR15702622 SRR15702623 SRR15702624 SRR15702625
  SRR15702626 SRR15702637 SRR15702647 SRR15702658 SRR15702659 SRR15702660
)

if [ -n "$RUNS_FILE" ]; then
  RUNS=()
  while IFS= read -r line; do
    if [ -n "$line" ]; then RUNS+=("$line"); fi
  done < "$RUNS_FILE"
fi

if [ -z "$MODE" ]; then
  echo "Usage: bash run_metaphlan_kaggle_final.sh {checkdb|test [SRR]|all|status|merge}"
  exit 1
fi

export PATH="$ENV_DIR/bin:$PATH"

if ! command -v metaphlan > /dev/null 2>&1; then
  echo "ERROR: metaphlan not found in $ENV_DIR/bin (set ENV_DIR to the folder of your conda environment)"
  exit 1
fi

mkdir -p "$FASTQ_DIR" \
         "$OUT_DIR/profiles" "$OUT_DIR/profiles_read_stats" \
         "$OUT_DIR/bowtie2out" "$OUT_DIR/logs"

# ------------------------------------------------------------
# Helpers
# ------------------------------------------------------------
mem_limit_gb() {
  local v=""
  if [ -r /sys/fs/cgroup/memory.max ]; then
    v=$(cat /sys/fs/cgroup/memory.max)
  elif [ -r /sys/fs/cgroup/memory/memory.limit_in_bytes ]; then
    v=$(cat /sys/fs/cgroup/memory/memory.limit_in_bytes)
  fi
  if [ -z "$v" ] || [ "$v" = "max" ] || [ "${#v}" -gt 13 ]; then
    free -g | awk '/^Mem:/ {print $2}'
  else
    echo $((v / 1024 / 1024 / 1024))
  fi
}

free_gb() {
  df -Pk "$1" | awk 'NR==2 {print int($4/1024/1024)}'
}

check_resources() {
  local mem free
  mem=$(mem_limit_gb)
  free=$(free_gb "$SCRATCH")
  echo "RAM available to the session: ${mem} GB (the Bowtie2 index needs ~21 GB)"
  echo "Free space in $SCRATCH: ${free} GB"
  if [ "$mem" -lt 26 ]; then
    echo "WARNING: less than 26 GB of RAM, the index may not fit (signal 9 = out of memory)."
  fi
  if [ "$free" -lt "$MIN_FREE_GB" ]; then
    echo "ERROR: less than $MIN_FREE_GB GB free in $SCRATCH"
    exit 1
  fi
}

check_db() {
  local suffix
  for suffix in \
    .1.bt2l .2.bt2l .3.bt2l .4.bt2l .rev.1.bt2l .rev.2.bt2l \
    .pkl _VINFO.csv _VSG.fna
  do
    if [ ! -s "$DB_DIR/$INDEX$suffix" ]; then
      echo "ERROR: missing database file $INDEX$suffix in $DB_DIR"
      exit 1
    fi
  done
}

is_done() {
  local run="$1"
  if [ -s "$OUT_DIR/profiles/${run}_profile.txt" ] && [ -s "$OUT_DIR/profiles_read_stats/${run}_read_stats.txt" ]; then
    return 0
  fi
  if [ -n "$PREV_DIR" ] && [ -s "$PREV_DIR/profiles/${run}_profile.txt" ] && [ -s "$PREV_DIR/profiles_read_stats/${run}_read_stats.txt" ]; then
    return 0
  fi
  return 1
}

over_budget() {
  awk -v e="$1" -v m="$MAX_HOURS" 'BEGIN { exit !(e > m * 3600) }'
}

write_versions() {
  {
    echo "metaphlan: $(metaphlan --version 2>&1 | grep -i version | head -1)"
    echo "index:     $INDEX"
    echo "date:      $(date -u +%Y-%m-%dT%H:%M:%SZ)"
  } > "$OUT_DIR/logs/versions.txt"
  if command -v micromamba > /dev/null 2>&1; then
    micromamba env export -p "$ENV_DIR" > "$OUT_DIR/logs/environment.yml" 2> /dev/null || true
  fi
}

# ------------------------------------------------------------
# Download one paired-end run from ENA and verify MD5.
# The two mates are downloaded in parallel into *.part files;
# a file with its final name is always complete and verified.
# ------------------------------------------------------------
fetch_fastq() {
  local run="$1"
  local row ftp md5 f i pid ok
  local -a F M pids

  rm -f "$FASTQ_DIR/${run}"_*.fastq.gz "$FASTQ_DIR/${run}"_*.fastq.gz.part

  row=$(curl -fsS --retry 5 --retry-all-errors --retry-delay 5 \
        "${ENA_API}?accession=${run}&result=read_run&fields=run_accession,fastq_ftp,fastq_md5&format=tsv" \
        | tail -n +2) || { echo "ERROR: ENA query failed for $run"; return 1; }

  ftp=$(echo "$row" | cut -f2)
  md5=$(echo "$row" | cut -f3)

  if [ -z "$ftp" ]; then
    echo "ERROR: no FASTQ links returned by ENA for $run"
    return 1
  fi

  IFS=';' read -ra F <<< "$ftp"
  IFS=';' read -ra M <<< "$md5"

  if [ "${#F[@]}" -ne 2 ] || [ "${#M[@]}" -ne 2 ]; then
    echo "ERROR: expected 2 FASTQ files for $run, found ${#F[@]}"
    return 1
  fi
  for i in 0 1; do
    f=$(basename "${F[$i]}")
    if [ "$f" != "${run}_$((i + 1)).fastq.gz" ]; then
      echo "ERROR: unexpected file name $f for $run"
      return 1
    fi
  done

  pids=()
  for i in 0 1; do
    f=$(basename "${F[$i]}")
    curl -fsSL --retry 5 --retry-all-errors --retry-delay 5 \
      -o "$FASTQ_DIR/$f.part" "https://${F[$i]}" &
    pids+=($!)
  done

  ok=0
  for pid in "${pids[@]}"; do
    if ! wait "$pid"; then ok=1; fi
  done
  if [ "$ok" -ne 0 ]; then
    echo "ERROR: download failed for $run"
    rm -f "$FASTQ_DIR/${run}"_*.fastq.gz.part
    return 1
  fi

  for i in 0 1; do
    f=$(basename "${F[$i]}")
    if ! echo "${M[$i]}  $FASTQ_DIR/$f.part" | md5sum -c --quiet - > /dev/null 2>&1; then
      echo "ERROR: MD5 mismatch for $f"
      rm -f "$FASTQ_DIR/${run}"_*.fastq.gz.part "$FASTQ_DIR/${run}"_*.fastq.gz
      return 1
    fi
    mv "$FASTQ_DIR/$f.part" "$FASTQ_DIR/$f"
  done
}

# ------------------------------------------------------------
# Profile one sample (FASTQ files must already be in $FASTQ_DIR)
# ------------------------------------------------------------
profile_sample() {
  local run="$1"
  local r1="$FASTQ_DIR/${run}_1.fastq.gz"
  local r2="$FASTQ_DIR/${run}_2.fastq.gz"
  local profile="$OUT_DIR/profiles/${run}_profile.txt"
  local stats="$OUT_DIR/profiles_read_stats/${run}_read_stats.txt"
  local bt2="$OUT_DIR/bowtie2out/${run}.bowtie2out.txt"
  local log="$OUT_DIR/logs/${run}.log"

  if [ ! -s "$r1" ] || [ ! -s "$r2" ]; then
    echo "ERROR: FASTQ files missing for $run"
    return 1
  fi

  rm -f "$bt2" "$profile.tmp" "$stats.tmp"
  echo "=== $run $(date -u +%Y-%m-%dT%H:%M:%SZ) ===" >> "$log"

  if ! metaphlan "$r1,$r2" \
      --input_type fastq \
      --bowtie2db "$DB_DIR" \
      -x "$INDEX" \
      --nproc "$NPROC" \
      --bowtie2out "$bt2" \
      --offline \
      --sample_id "$run" \
      -o "$profile.tmp" >> "$log" 2>&1; then
    echo "ERROR: MetaPhlAn profiling failed for $run (see $log)"
    tail -n 15 "$log"
    return 1
  fi
  if [ ! -s "$profile.tmp" ]; then
    echo "ERROR: empty profile for $run"
    return 1
  fi

  if ! metaphlan "$bt2" \
      --input_type bowtie2out \
      --bowtie2db "$DB_DIR" \
      -x "$INDEX" \
      --offline \
      -t rel_ab_w_read_stats \
      --sample_id "$run" \
      -o "$stats.tmp" >> "$log" 2>&1; then
    echo "ERROR: read statistics failed for $run (see $log)"
    tail -n 15 "$log"
    return 1
  fi
  if [ ! -s "$stats.tmp" ]; then
    echo "ERROR: empty read statistics for $run"
    return 1
  fi

  mv "$stats.tmp" "$stats"
  mv "$profile.tmp" "$profile"
  rm -f "$r1" "$r2"
}

# ------------------------------------------------------------
# Process a list of samples. While sample i is profiled, the
# FASTQ files of sample i+1 are downloaded in the background.
# Return codes: 0 = all done, 1 = some samples failed,
#               3 = stopped because of the time budget
# ------------------------------------------------------------
run_batch() {
  local -a TODO=()
  local run next n i got
  local START now dl0 dl1 pf0 pf1 bytes
  local PF_PID="" PF_RUN=""
  local FAILED="" STOPPED=0
  local TIMING="$OUT_DIR/logs/timing.tsv"

  for run in "$@"; do
    if is_done "$run"; then
      echo "[skip] $run already profiled"
    else
      TODO+=("$run")
    fi
  done
  n=${#TODO[@]}
  echo "Samples requested: $#, already done: $(($# - n)), to process: $n"

  if [ ! -s "$TIMING" ]; then
    printf 'run\tdownload_wait_s\tprofiling_s\tfastq_bytes\n' > "$TIMING"
  fi

  START=$(date +%s)

  for ((i = 0; i < n; i++)); do
    run="${TODO[$i]}"

    now=$(date +%s)
    if over_budget $((now - START)); then
      echo "[stop] time budget of ${MAX_HOURS} h reached: $((n - i)) samples not processed"
      STOPPED=1
      break
    fi

    dl0=$(date +%s)
    got=0
    if [ "$PF_RUN" = "$run" ]; then
      if wait "$PF_PID"; then
        got=1
      else
        echo "[warn] background download of $run failed, retrying"
      fi
      PF_PID=""
      PF_RUN=""
    fi
    if [ "$got" -eq 0 ]; then
      if ! fetch_fastq "$run"; then
        echo "[fail] $run (download)"
        FAILED="$FAILED $run"
        continue
      fi
    fi
    dl1=$(date +%s)

    if [ -z "$PF_RUN" ] && [ $((i + 1)) -lt "$n" ]; then
      next="${TODO[$((i + 1))]}"
      fetch_fastq "$next" > "$OUT_DIR/logs/${next}.fetch.log" 2>&1 &
      PF_PID=$!
      PF_RUN="$next"
    fi

    bytes=$(cat "$FASTQ_DIR/${run}_1.fastq.gz" "$FASTQ_DIR/${run}_2.fastq.gz" | wc -c | tr -d ' ')

    pf0=$(date +%s)
    if profile_sample "$run"; then
      pf1=$(date +%s)
      printf '%s\t%s\t%s\t%s\n' "$run" $((dl1 - dl0)) $((pf1 - pf0)) "$bytes" >> "$TIMING"
      echo "[done] $run  (download wait $((dl1 - dl0)) s, profiling $((pf1 - pf0)) s, $(date -u +%H:%M:%S) UTC)"
    else
      echo "[fail] $run (profiling)"
      FAILED="$FAILED $run"
      rm -f "$FASTQ_DIR/${run}"_*.fastq.gz
    fi
  done

  if [ -n "$PF_PID" ]; then
    pkill -P "$PF_PID" 2> /dev/null || true
    kill "$PF_PID" 2> /dev/null || true
    wait "$PF_PID" 2> /dev/null || true
    rm -f "$FASTQ_DIR"/*.fastq.gz "$FASTQ_DIR"/*.fastq.gz.part
  fi

  echo "Profiled (this run + earlier): $(find "$OUT_DIR/profiles_read_stats" -maxdepth 1 -name '*_read_stats.txt' -type f | wc -l | tr -d ' ') files in $OUT_DIR"
  if [ -n "$FAILED" ]; then
    echo "FAILED samples:$FAILED"
    return 1
  fi
  if [ "$STOPPED" -eq 1 ]; then
    echo "Re-run the same command in a new session (PREV_DIR=<previous results folder>) to continue."
    return 3
  fi
  return 0
}

# ------------------------------------------------------------
# Modes
# ------------------------------------------------------------
case "$MODE" in

  checkdb)
    echo "Database folder: $DB_DIR"
    check_db
    echo "All 9 database files are present."
    du -shL "$DB_DIR"
    ;;

  test)
    check_resources
    check_db
    write_versions
    echo "Test sample: $TEST_RUN"
    run_batch "$TEST_RUN"
    echo "--- profile (first lines) ---"
    head -n 12 "$OUT_DIR/profiles/${TEST_RUN}_profile.txt"
    echo "--- read statistics (first lines) ---"
    head -n 12 "$OUT_DIR/profiles_read_stats/${TEST_RUN}_read_stats.txt"
    echo "--- timing ---"
    cat "$OUT_DIR/logs/timing.tsv"
    ;;

  all)
    check_resources
    check_db
    write_versions
    run_batch "${RUNS[@]}"
    ;;

  status)
    DONE=0
    PENDING=""
    for RUN in "${RUNS[@]}"; do
      if is_done "$RUN"; then
        DONE=$((DONE + 1))
      else
        PENDING="$PENDING $RUN"
      fi
    done
    echo "Done: $DONE / ${#RUNS[@]}"
    echo "Pending:${PENDING:- none}"
    ;;

  merge)
    if [ -n "$PREV_DIR" ]; then
      for d in profiles profiles_read_stats; do
        for f in "$PREV_DIR/$d"/*.txt; do
          [ -e "$f" ] || continue
          if [ ! -e "$OUT_DIR/$d/$(basename "$f")" ]; then
            cp "$f" "$OUT_DIR/$d/"
          fi
        done
      done
    fi

    MISSING=""
    FILES=()
    for RUN in "${RUNS[@]}"; do
      if [ -s "$OUT_DIR/profiles/${RUN}_profile.txt" ] && [ -s "$OUT_DIR/profiles_read_stats/${RUN}_read_stats.txt" ]; then
        FILES+=("$OUT_DIR/profiles/${RUN}_profile.txt")
      else
        MISSING="$MISSING $RUN"
      fi
    done
    if [ -n "$MISSING" ]; then
      echo "ERROR: missing outputs for:$MISSING"
      exit 1
    fi

    echo "Merging ${#FILES[@]} profiles"
    merge_metaphlan_tables.py "${FILES[@]}" > "$OUT_DIR/merged_abundance_table.txt"

    N_COLUMNS=$(awk -F '\t' '$1=="clade_name" {print NF-1; exit}' "$OUT_DIR/merged_abundance_table.txt")
    if [ "$N_COLUMNS" != "${#RUNS[@]}" ]; then
      echo "ERROR: merged table has '${N_COLUMNS:-no header}' sample columns, expected ${#RUNS[@]}"
      exit 1
    fi

    grep -v '^#' "$OUT_DIR/merged_abundance_table.txt" \
      | grep -E "s__|clade_name" \
      | grep -v "t__" \
      | sed "s/^.*|//g" \
      > "$OUT_DIR/merged_abundance_table_species.txt"

    tar --exclude='bowtie2out' -czf "$(dirname "$OUT_DIR")/metaphlan_results.tar.gz" \
        -C "$(dirname "$OUT_DIR")" "$(basename "$OUT_DIR")"

    echo "Sample columns: $N_COLUMNS"
    echo "Column names (first 3): $(awk -F '\t' '$1=="clade_name" {print $2, $3, $4; exit}' "$OUT_DIR/merged_abundance_table.txt")"
    echo "Written: $OUT_DIR/merged_abundance_table.txt"
    echo "Written: $OUT_DIR/merged_abundance_table_species.txt"
    echo "Archive: $(dirname "$OUT_DIR")/metaphlan_results.tar.gz"
    ;;

  *)
    echo "Usage: bash run_metaphlan_kaggle_final.sh {checkdb|test [SRR]|all|status|merge}"
    exit 1
    ;;
esac
