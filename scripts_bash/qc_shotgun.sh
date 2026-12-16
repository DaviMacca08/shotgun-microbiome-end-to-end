#!/bin/bash

# ============================================================
# Shotgun (WGS) DATASET - RAW READ QC
# Project: PRJNA759642
# ============================================================


# ============================================================
# 1. ENVIRONMENT
# ============================================================

conda activate rnaseq

# ============================================================
# 2. DIRECTORIES
# ============================================================

RAW_DIR="../data/fastq_shotgun_main_cohort"
FASTQC_DIR="../results/fastqc"
MULTIQC_DIR="../results/multiqc"

mkdir -p "$FASTQC_DIR"
mkdir -p "$MULTIQC_DIR"

RUNS=(
SRR15702533 SRR15702550 SRR15702565 SRR15702576 SRR15702585 SRR15702586 
SRR15702587 SRR15702588 SRR15702589 SRR15702590 SRR15702591 SRR15702592 
SRR15702593 SRR15702594 SRR15702595 SRR15702596 SRR15702597 SRR15702598
SRR15702599 SRR15702600 SRR15702601 SRR15702602 SRR15702604 SRR15702606
SRR15702608 SRR15702610 SRR15702612 SRR15702614 SRR15702616 SRR15702618
SRR15702620 SRR15702621 SRR15702622 SRR15702623 SRR15702624 SRR15702625
SRR15702626 SRR15702637 SRR15702647 SRR15702658 SRR15702659 SRR15702660
)

# ============================================================
# 3. WORKING DIRECTORY
# ============================================================

echo "Working directory: $(pwd)"
echo "Raw data directory: $RAW_DIR"

# ============================================================
# 5. CHECK INPUT FILES
# ============================================================

echo "Checking FASTQ files..."

for RUN in "${RUNS[@]}"; do

  if ! ls "$RAW_DIR/${RUN}"_*.fastq.gz >/dev/null 2>&1; then
    echo "ERROR: FASTQ files not found for $RUN"
    exit 1
  fi

done

echo "All FASTQ files found."


# ============================================================
# 6. FASTQC
# ============================================================

echo "Running FastQC..."

for RUN in "${RUNS[@]}"; do

  echo "Processing $RUN..."

  fastqc \
    -t 4 \
    -o "$FASTQC_DIR" \
    "$RAW_DIR/${RUN}"_*.fastq.gz

done


# ============================================================
# 7. MULTIQC
# ============================================================

echo "Running MultiQC..."

multiqc \
  "$FASTQC_DIR" \
  -o "$MULTIQC_DIR"


# ============================================================
# 8. COMPLETION
# ============================================================

echo "QC completed successfully."
echo "FastQC reports: $FASTQC_DIR"
echo "MultiQC report: $MULTIQC_DIR"