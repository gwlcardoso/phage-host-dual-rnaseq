#!/usr/bin/env bash
# =============================================================================
# Phage-host RNA-seq gene counting with featureCounts
# Author: Guilherme Wenceslau
# Year: 2025
#
# Host and phage annotations use different ID fields, so each genome is counted
# separately on the same BAM files:
#   host  (NCBI RefSeq GFF3)      -t CDS -g locus_tag
#   phage (Pelican/Pharokka GFF)  -t CDS -g ID
#
# Usage:   ./3.gene_counting.sh -b BAM_DIR -H HOST.gff -P PHAGE.gff -o OUT_DIR [-s 0|1|2] [-t THREADS]
#          (-H or -P alone counts only that genome)
# Input:   BAM_DIR/<sample>.sorted.bam (from 2.mapping.sh)
# Output:  OUT_DIR/host/<sample>.tsv and OUT_DIR/phage/<sample>.tsv (one featureCounts table per sample)
# Next:    Rscript 4.counts_processing.R OUT_DIR/host  PA14_<phage>_counts.tsv          (DESeq2 input)
#          Rscript 4.counts_processing.R OUT_DIR/phage <phage>_counts.tsv --phage      (temporal analysis input)
# =============================================================================

set -euo pipefail
shopt -s nullglob

# ---- Parameters (edit here or override as environment variables) ----
THREADS="${THREADS:-8}"
STRAND="${STRAND:-0}"                  # 0 = unstranded, 1 = stranded, 2 = reversely stranded
HOST_FEATURE="${HOST_FEATURE:-CDS}"
HOST_ATTRIBUTE="${HOST_ATTRIBUTE:-locus_tag}"
PHAGE_FEATURE="${PHAGE_FEATURE:-CDS}"
PHAGE_ATTRIBUTE="${PHAGE_ATTRIBUTE:-ID}"

usage() { echo "Usage: $(basename "$0") -b BAM_DIR -H HOST_GFF -P PHAGE_GFF -o OUT_DIR [-s 0|1|2] [-t THREADS]"; }
log()   { echo "[$(date '+%F %T')] $*"; }

while getopts ":b:H:P:o:s:t:h" opt; do
  case "$opt" in
    b) BAM_DIR="$OPTARG" ;;
    H) HOST_GFF="$OPTARG" ;;
    P) PHAGE_GFF="$OPTARG" ;;
    o) OUT_DIR="$OPTARG" ;;
    s) STRAND="$OPTARG" ;;
    t) THREADS="$OPTARG" ;;
    h) usage; exit 0 ;;
    *) usage >&2; exit 1 ;;
  esac
done
[[ -n "${BAM_DIR:-}" && -n "${OUT_DIR:-}" ]] || { usage >&2; exit 1; }
[[ -n "${HOST_GFF:-}${PHAGE_GFF:-}" ]] || { echo "ERROR: give a host (-H) and/or phage (-P) annotation" >&2; exit 1; }

BAMS=("$BAM_DIR"/*.sorted.bam)
(( ${#BAMS[@]} )) || { echo "ERROR: no *.sorted.bam files in $BAM_DIR" >&2; exit 1; }

# count_genome <name> <annotation> <feature type> <ID attribute>
count_genome() {
  local name=$1 gff=$2 feature=$3 attribute=$4 bam s
  local dir="$OUT_DIR/$name"
  mkdir -p "$dir/logs"
  log "Counting $name genes (-t $feature -g $attribute -s $STRAND)"

  for bam in "${BAMS[@]}"; do
    s=$(basename "$bam" .sorted.bam)
    log "  $s"
    featureCounts -T "$THREADS" -p --countReadPairs -s "$STRAND" \
      -a "$gff" -t "$feature" -g "$attribute" \
      -o "$dir/${s}.tsv" "$bam" > "$dir/logs/${s}.featureCounts.log" 2>&1
  done
}

if [[ -n "${HOST_GFF:-}" ]];  then count_genome host  "$HOST_GFF"  "$HOST_FEATURE"  "$HOST_ATTRIBUTE";  fi
if [[ -n "${PHAGE_GFF:-}" ]]; then count_genome phage "$PHAGE_GFF" "$PHAGE_FEATURE" "$PHAGE_ATTRIBUTE"; fi

log "Done. Counts in: $OUT_DIR"
