#!/usr/bin/env bash
# =============================================================================
# Phage-host RNA-seq read quality control and trimming
# Author: Guilherme Wenceslau
# Year: 2025
#
# Per sample:
#   R1: cutadapt (index/adapter) -> fastp (adapter, poly-G)
#   R2: fastp (adapter, poly-G)  -> fastp (remove first 16 nt)
#   repair.sh (restore pairing)  -> fastp paired-end (poly-X, final filter)
# FastQC + MultiQC before and after trimming.
#
# Usage:   ./1.qc_trimming.sh -i RAW_DIR -o OUT_DIR [-t THREADS] [-c]
# Input:   RAW_DIR/<sample>_R1.fastq.gz and <sample>_R2.fastq.gz, e.g. ZC01_T15_rep2_R1.fastq.gz
#          (other names: set R1_SUFFIX / R2_SUFFIX, e.g. R1_SUFFIX=_R1_001.fastq.gz)
# Output:  OUT_DIR/06_fastp_pe/<sample>_R1_fastp.fq.gz / <sample>_R2_fastp.fq.gz
# =============================================================================

set -euo pipefail
shopt -s nullglob

# ---- Parameters (edit here or override as environment variables) ----
THREADS="${THREADS:-8}"
QUAL="${QUAL:-20}"
MINLEN="${MINLEN:-36}"
TRIM_R2_FRONT="${TRIM_R2_FRONT:-16}"
R1_SUFFIX="${R1_SUFFIX:-_R1.fastq.gz}"   # raw files: <sample>_R1.fastq.gz, e.g. ZC01_T15_rep2_R1.fastq.gz
R2_SUFFIX="${R2_SUFFIX:-_R2.fastq.gz}"
R1_INDEX_ADAPTER="${R1_INDEX_ADAPTER:-CCCTGCNNNNNNNNNNAGATCGGAAGAGC}"
FASTP_ADAPTER_R1="${FASTP_ADAPTER_R1:-AGATCGGAAGAGCACACGTCTGAACTCCAGTCA}"
FASTP_ADAPTER_R2="${FASTP_ADAPTER_R2:-AGATCGGAAGAGC}"
CLEAN=false

usage() { echo "Usage: $(basename "$0") -i RAW_DIR -o OUT_DIR [-t THREADS] [-c (delete intermediate reads)]"; }
log()   { echo "[$(date '+%F %T')] $*"; }

while getopts ":i:o:t:ch" opt; do
  case "$opt" in
    i) RAW_DIR="$OPTARG" ;;
    o) OUT_DIR="$OPTARG" ;;
    t) THREADS="$OPTARG" ;;
    c) CLEAN=true ;;
    h) usage; exit 0 ;;
    *) usage >&2; exit 1 ;;
  esac
done
[[ -n "${RAW_DIR:-}" && -n "${OUT_DIR:-}" ]] || { usage >&2; exit 1; }

TMP="${OUT_DIR}/intermediate"     # intermediate reads
FINAL="${OUT_DIR}/06_fastp_pe"    # final reads for mapping
QC="${OUT_DIR}/qc"
LOGS="${OUT_DIR}/logs"            # tool logs and fastp/cutadapt reports
mkdir -p "$TMP" "$FINAL" "$QC/raw_fastqc" "$QC/final_fastqc" "$LOGS"

R1_FILES=("$RAW_DIR"/*"$R1_SUFFIX")
(( ${#R1_FILES[@]} )) || { echo "ERROR: no *$R1_SUFFIX files in $RAW_DIR" >&2; exit 1; }

# ---- Raw read QC ----
log "FastQC on raw reads"
RAW_FILES=()
for R1 in "${R1_FILES[@]}"; do RAW_FILES+=("$R1" "${R1%"$R1_SUFFIX"}$R2_SUFFIX"); done
fastqc -t "$THREADS" -o "$QC/raw_fastqc" "${RAW_FILES[@]}" > "$LOGS/fastqc_raw.log" 2>&1
multiqc -f -o "$QC/raw_multiqc" "$QC/raw_fastqc" > "$LOGS/multiqc_raw.log" 2>&1

# ---- Trimming, per sample ----
for R1 in "${R1_FILES[@]}"; do
  s=$(basename "$R1" "$R1_SUFFIX")
  R2="$RAW_DIR/${s}${R2_SUFFIX}"
  [[ -f "$R2" ]] || { echo "ERROR: missing R2 for $s" >&2; exit 1; }
  log "Trimming $s"

  # R1: index/adapter removal and 3' quality trimming
  cutadapt -a "$R1_INDEX_ADAPTER" --cores="$THREADS" -q "$QUAL" -m "$MINLEN" \
    -o "$TMP/${s}_R1_cutadapt.fastq.gz" "$R1" > "$LOGS/${s}.cutadapt.log" 2>&1

  # R1: residual adapter, poly-G, quality/length filter
  fastp -i "$TMP/${s}_R1_cutadapt.fastq.gz" -o "$TMP/${s}_R1_fastp.fastq.gz" \
    -q "$QUAL" -l "$MINLEN" --adapter_sequence="$FASTP_ADAPTER_R1" --trim_poly_g --thread "$THREADS" \
    --html "$LOGS/${s}_R1_fastp.html" --json "$LOGS/${s}_R1_fastp.json" 2> "$LOGS/${s}.fastp_R1.log"

  # R2: adapter, poly-G, quality/length filter
  fastp -i "$R2" -o "$TMP/${s}_R2_fastp.fastq.gz" \
    -q "$QUAL" -l "$MINLEN" --adapter_sequence="$FASTP_ADAPTER_R2" --trim_poly_g --thread "$THREADS" \
    --html "$LOGS/${s}_R2_fastp.html" --json "$LOGS/${s}_R2_fastp.json" 2> "$LOGS/${s}.fastp_R2.log"

  # R2: remove the first nucleotides
  fastp -i "$TMP/${s}_R2_fastp.fastq.gz" -o "$TMP/${s}_R2_fastp2.fastq.gz" \
    -q "$QUAL" -l "$MINLEN" --trim_front1 "$TRIM_R2_FRONT" --trim_poly_g --thread "$THREADS" \
    --html "$LOGS/${s}_R2_fastp2.html" --json "$LOGS/${s}_R2_fastp2.json" 2> "$LOGS/${s}.fastp_R2_fronttrim.log"

  # Restore read pairing (R1 and R2 were filtered independently)
  repair.sh in1="$TMP/${s}_R1_fastp.fastq.gz" in2="$TMP/${s}_R2_fastp2.fastq.gz" \
    out1="$TMP/${s}_R1.fixed.fastq.gz" out2="$TMP/${s}_R2.fixed.fastq.gz" \
    outsingle="$TMP/${s}_singletons.fastq.gz" tossbrokenreads=t overwrite=t > "$LOGS/${s}.repair.log" 2>&1

  # Final paired-end filtering
  fastp -i "$TMP/${s}_R1.fixed.fastq.gz" -I "$TMP/${s}_R2.fixed.fastq.gz" \
    -o "$FINAL/${s}_R1_fastp.fq.gz" -O "$FINAL/${s}_R2_fastp.fq.gz" \
    --unpaired1 "$FINAL/${s}_R1.unpaired.fq.gz" --unpaired2 "$FINAL/${s}_R2.unpaired.fq.gz" \
    -x -q "$QUAL" -l "$MINLEN" --thread "$THREADS" \
    --html "$FINAL/${s}_report.html" --json "$FINAL/${s}_report.json" 2> "$LOGS/${s}.fastp_PE.log"

  if [[ "$CLEAN" == true ]]; then rm -f "$TMP/${s}"_*.fastq.gz; fi
done

# ---- Final QC ----
log "FastQC on final reads"
fastqc -t "$THREADS" -o "$QC/final_fastqc" "$FINAL"/*_R[12]_fastp.fq.gz > "$LOGS/fastqc_final.log" 2>&1
multiqc -f -o "$QC/final_multiqc" "$QC/final_fastqc" "$FINAL" "$LOGS" > "$LOGS/multiqc_final.log" 2>&1

log "Done. Reads for mapping: $FINAL"
