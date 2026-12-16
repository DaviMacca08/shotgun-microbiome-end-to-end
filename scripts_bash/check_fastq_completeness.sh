#!/bin/bash

# ============================================================
# FASTQ COMPLETENESS CHECK - SHOTGUN MAIN COHORT
# Project: PRJNA759642
# ============================================================
# Usage:   bash check_fastq_completeness.sh "/path/to/fastq_shotgun_main_cohort"
#
# Requires, inside the FASTQ directory:
#   run_report.tsv   (columns: run_accession, fastq_ftp, fastq_md5)
# Requires installed tools:
#   seqkit           (micromamba install -c conda-forge -c bioconda seqkit)
#
# Checks performed:
#   1. Every expected file exists and is not empty
#   2. MD5 of each file matches the ENA checksum
#   3. Each gzip archive is intact (gzip -t)
#   4. Read counts per file, and R1 == R2 for every run
#   5. R1 read count compared with the ENA read_count (informative)
#   6. No unexpected extra FASTQ files in the directory
# Output: completeness/ folder with TSV reports and a final PASS/FAIL
# ============================================================
set -o pipefail

FASTQ_DIR="${1:-.}"
JOBS=4
REPORT="run_report.tsv"
OUT="completeness"
PROJECT="PRJNA759642"

cd "$FASTQ_DIR" || { echo "ERROR: cannot enter directory: $FASTQ_DIR"; exit 1; }
echo "Working directory: $(pwd)"

if [ ! -s "$REPORT" ]; then
  echo "ERROR: $REPORT not found in $(pwd)"
  exit 1
fi

if ! command -v seqkit > /dev/null 2>&1; then
  echo "ERROR: seqkit not found. Activate your environment or install it first."
  exit 1
fi

mkdir -p "$OUT"

# ------------------------------------------------------------
# 1. EXPECTED FILES (run, file name, expected MD5)
# ------------------------------------------------------------
tail -n +2 "$REPORT" | while IFS=$'\t' read -r run ftp md5; do
  IFS=';' read -ra F <<< "$ftp"
  IFS=';' read -ra M <<< "$md5"
  for i in "${!F[@]}"; do
    printf '%s\t%s\t%s\n' "$run" "$(basename "${F[$i]}")" "${M[$i]}"
  done
done > "$OUT/expected.tsv"

N_EXPECTED=$(wc -l < "$OUT/expected.tsv" | tr -d ' ')
echo "Expected FASTQ files: $N_EXPECTED"

# ------------------------------------------------------------
# 2. PER-FILE CHECKS: existence, MD5, gzip integrity
# ------------------------------------------------------------
check_one() {
  f="$1"
  if [ ! -s "$f" ]; then
    printf '%s\tMISSING\tNA\tNA\n' "$f"
    return
  fi
  if command -v md5sum > /dev/null 2>&1; then
    m=$(md5sum "$f" | cut -d' ' -f1)
  else
    m=$(md5 -q "$f")
  fi
  if gzip -t "$f" 2> /dev/null; then g="OK"; else g="FAIL"; fi
  printf '%s\tPRESENT\t%s\t%s\n' "$f" "$m" "$g"
}
export -f check_one

echo "Checking MD5 and gzip integrity ($JOBS parallel jobs, this takes a few minutes)..."
cut -f2 "$OUT/expected.tsv" | xargs -P "$JOBS" -I{} bash -c 'check_one "$@"' _ {} > "$OUT/file_checks.tsv"

# ------------------------------------------------------------
# 3. READ COUNTS AND READ LENGTHS (only intact files)
# ------------------------------------------------------------
echo "Counting reads with seqkit..."
awk -F'\t' '$2=="PRESENT" && $4=="OK" {print $1}' "$OUT/file_checks.tsv" > "$OUT/intact_files.txt"

if [ -s "$OUT/intact_files.txt" ]; then
  xargs seqkit stats -T -j "$JOBS" < "$OUT/intact_files.txt" > "$OUT/seqkit_stats.tsv"
else
  : > "$OUT/seqkit_stats.tsv"
fi

# ------------------------------------------------------------
# 4. FILE-LEVEL REPORT
# ------------------------------------------------------------
awk -F'\t' -v OFS='\t' '
  FILENAME==ARGV[1] { run[$2]=$1; md5e[$2]=$3; order[++n]=$2; next }
  FILENAME==ARGV[2] { st[$1]=$2; md5o[$1]=$3; gz[$1]=$4; next }
  FNR>1 { nseq[$1]=$4; minl[$1]=$6; avgl[$1]=$7; maxl[$1]=$8 }
  END {
    print "run","file","status","md5","gzip","reads","min_len","avg_len","max_len"
    for (i=1; i<=n; i++) {
      f = order[i]
      status = (f in st) ? st[f] : "MISSING"
      md5s = (status=="PRESENT") ? ((md5o[f]==md5e[f]) ? "OK" : "FAIL") : "NA"
      print run[f], f, status, md5s, (f in gz ? gz[f] : "NA"), \
            (f in nseq ? nseq[f] : "NA"), (f in minl ? minl[f] : "NA"), \
            (f in avgl ? avgl[f] : "NA"), (f in maxl ? maxl[f] : "NA")
    }
  }' "$OUT/expected.tsv" "$OUT/file_checks.tsv" "$OUT/seqkit_stats.tsv" > "$OUT/file_report.tsv"

# ------------------------------------------------------------
# 5. RUN-LEVEL REPORT: R1 vs R2 and comparison with ENA read_count
# ------------------------------------------------------------
echo "Fetching read counts from ENA..."
if ! curl -s -f "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${PROJECT}&result=read_run&fields=run_accession,read_count&format=tsv" \
     -o "$OUT/ena_read_counts.tsv"; then
  echo "WARNING: ENA query failed, ENA read count comparison will be NA."
  printf 'run_accession\tread_count\n' > "$OUT/ena_read_counts.tsv"
fi

awk -F'\t' -v OFS='\t' '
  FILENAME==ARGV[1] { if (FNR>1) ena[$1]=$2; next }
  FNR>1 {
    runs[$1]=1
    if ($2 ~ /_1\.fastq\.gz$/) n1[$1]=$6
    else if ($2 ~ /_2\.fastq\.gz$/) n2[$1]=$6
  }
  END {
    print "run","reads_R1","reads_R2","pair_status","ena_read_count","ena_status"
    for (x in runs) {
      pair = (n1[x]!="" && n1[x]!="NA" && n1[x]==n2[x]) ? "OK" : "FAIL"
      e = (x in ena) ? ena[x] : "NA"
      es = (e=="NA") ? "NA" : ((e==n1[x]) ? "OK" : "CHECK")
      print x, n1[x], n2[x], pair, e, es
    }
  }' "$OUT/ena_read_counts.tsv" "$OUT/file_report.tsv" > "$OUT/pair_report_unsorted.tsv"

{ head -n 1 "$OUT/pair_report_unsorted.tsv"; tail -n +2 "$OUT/pair_report_unsorted.tsv" | sort; } > "$OUT/pair_report.tsv"
rm "$OUT/pair_report_unsorted.tsv"

# ------------------------------------------------------------
# 6. UNEXPECTED FILES
# ------------------------------------------------------------
ls *.fastq.gz 2> /dev/null | sort > "$OUT/on_disk.txt"
cut -f2 "$OUT/expected.tsv" | sort > "$OUT/expected_names.txt"
comm -13 "$OUT/expected_names.txt" "$OUT/on_disk.txt" > "$OUT/unexpected_files.txt"

# ------------------------------------------------------------
# 7. SUMMARY
# ------------------------------------------------------------
N_MISSING=$(awk -F'\t' 'NR>1 && $3=="MISSING"' "$OUT/file_report.tsv" | wc -l | tr -d ' ')
N_MD5_FAIL=$(awk -F'\t' 'NR>1 && $4=="FAIL"' "$OUT/file_report.tsv" | wc -l | tr -d ' ')
N_GZ_FAIL=$(awk -F'\t' 'NR>1 && $5=="FAIL"' "$OUT/file_report.tsv" | wc -l | tr -d ' ')
N_PAIR_FAIL=$(awk -F'\t' 'NR>1 && $4=="FAIL"' "$OUT/pair_report.tsv" | wc -l | tr -d ' ')
N_ENA_CHECK=$(awk -F'\t' 'NR>1 && $6=="CHECK"' "$OUT/pair_report.tsv" | wc -l | tr -d ' ')
N_UNEXPECTED=$(wc -l < "$OUT/unexpected_files.txt" | tr -d ' ')

echo ""
echo "================ COMPLETENESS SUMMARY ================"
echo "Expected files:              $N_EXPECTED"
echo "Missing or empty files:      $N_MISSING"
echo "MD5 mismatches:              $N_MD5_FAIL"
echo "Corrupted gzip archives:     $N_GZ_FAIL"
echo "Runs with R1 != R2 reads:    $N_PAIR_FAIL"
echo "Runs differing from ENA:     $N_ENA_CHECK (informative)"
echo "Unexpected extra files:      $N_UNEXPECTED"
echo "-------------------------------------------------------"

if [ "$N_MISSING" -eq 0 ] && [ "$N_MD5_FAIL" -eq 0 ] && [ "$N_GZ_FAIL" -eq 0 ] && [ "$N_PAIR_FAIL" -eq 0 ]; then
  echo "RESULT: PASS - all files are complete and intact"
  STATUS=0
else
  echo "RESULT: FAIL - see the reports in $OUT/ (file_report.tsv, pair_report.tsv)"
  echo "Problem files:"
  awk -F'\t' 'NR>1 && ($3=="MISSING" || $4=="FAIL" || $5=="FAIL") {print "  " $2 "  [" $3 ", md5=" $4 ", gzip=" $5 "]"}' "$OUT/file_report.tsv"
  STATUS=1
fi

echo "Reports saved in: $(pwd)/$OUT"
exit $STATUS
