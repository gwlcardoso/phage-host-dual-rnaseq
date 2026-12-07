#!/usr/bin/env bash
# =============================================================================
# Phage-host RNA-seq mapping with Bowtie2
# Author: Guilherme Wenceslau
# Year: 2025
#
# Maps trimmed paired-end reads to a concatenated host + phage reference and
# writes sorted, indexed BAM files.
#
# Usage:   ./2.mapping.sh -i READS_DIR -x INDEX_PREFIX -o OUT_DIR [-t THREADS]
#          ./2.mapping.sh -i READS_DIR -x INDEX_PREFIX -r HOST.fasta -r PHAGE.fasta -o OUT_DIR
#            (-r: build the index first from the host and phage genomes)
# Input:   READS_DIR/<sample>_R1_fastp.fq.gz / <sample>_R2_fastp.fq.gz (from 1.qc_trimming.sh)
# Output:  OUT_DIR/<sample>.sorted.bam (+ .bai) and OUT_DIR/<sample>_bowtie2.log
# =============================================================================

set -euo pipefail
shopt -s nullglob

# ---- Parameters (edit here or override as environment variables) ----
THREADS="${THREADS:-8}"
BOWTIE2_MODE="${BOWTIE2_MODE:---very-sensitive-local}"
REF_FASTA=()

usage() { echo "Usage: $(basename "$0") -i READS_DIR -x INDEX_PREFIX -o OUT_DIR [-r FASTA (repeat) to build the index] [-t THREADS]"; }
log()   { echo "[$(date '+%F %T')] $*"; }

while getopts ":i:x:o:r:t:h" opt; do
  case "$opt" in
    i) READS_DIR="$OPTARG" ;;
    x) INDEX="$OPTARG" ;;
    o) OUT_DIR="$OPTARG" ;;
    r) REF_FASTA+=("$OPTARG") ;;
    t) THREADS="$OPTARG" ;;
    h) usage; exit 0 ;;
    *) usage >&2; exit 1 ;;
  esac
done
[[ -n "${READS_DIR:-}" && -n "${INDEX:-}" && -n "${OUT_DIR:-}" ]] || { usage >&2; exit 1; }
mkdir -p "$OUT_DIR"

# ---- Optional: build the Bowtie2 index from host + phage genomes ----
if (( ${#REF_FASTA[@]} )); then
  log "Building Bowtie2 index $INDEX from: ${REF_FASTA[*]}"
  mkdir -p "$(dirname "$INDEX")"
  cat "${REF_FASTA[@]}" > "${INDEX}.fasta"
  bowtie2-build --threads "$THREADS" "${INDEX}.fasta" "$INDEX" > "${INDEX}.build.log" 2>&1
fi
[[ -f "${INDEX}.1.bt2" || -f "${INDEX}.1.bt2l" ]] || { echo "ERROR: Bowtie2 index not found: $INDEX" >&2; exit 1; }

R1_FILES=("$READS_DIR"/*_R1_fastp.fq.gz)
(( ${#R1_FILES[@]} )) || { echo "ERROR: no *_R1_fastp.fq.gz files in $READS_DIR" >&2; exit 1; }

# ---- Mapping, per sample ----
for R1 in "${R1_FILES[@]}"; do
  s=$(basename "$R1" _R1_fastp.fq.gz)
  R2="$READS_DIR/${s}_R2_fastp.fq.gz"
  [[ -f "$R2" ]] || { echo "ERROR: missing R2 for $s: $R2" >&2; exit 1; }
  log "Mapping $s"

  bowtie2 "$BOWTIE2_MODE" -p "$THREADS" -x "$INDEX" -1 "$R1" -2 "$R2" \
      2> "$OUT_DIR/${s}_bowtie2.log" \
    | samtools sort -@ "$THREADS" -o "$OUT_DIR/${s}.sorted.bam" -

  samtools index "$OUT_DIR/${s}.sorted.bam"
  samtools quickcheck -v "$OUT_DIR/${s}.sorted.bam"
  log "  $(grep 'overall alignment rate' "$OUT_DIR/${s}_bowtie2.log")"
done

log "Done. BAM files for counting: $OUT_DIR"
