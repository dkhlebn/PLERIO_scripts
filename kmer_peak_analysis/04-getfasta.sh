#!/usr/bin/env bash
set -euo pipefail

MERGED_DIR="/mnt/scratch/users/dkhlebn/RPI_ML/narrow_peaks_merged"
OUT_DIR="/mnt/scratch/users/dkhlebn/RPI_ML/peaks_processed"
FASTA="./GRCh38.p14.primary.fna"

mkdir -p "$OUT_DIR"

for bed in "$MERGED_DIR"/*.peaks.ann.bed; do
    base=$(basename "$bed" .peaks.ann.bed)
    tmp_fa="./tmp/${base}.tmp.fa"
    out="${OUT_DIR}/${base}.peaks.seq.bed"

    echo "=== Processing $base ==="

    bedtools getfasta \
        -fi "$FASTA" \
        -bed "$bed" \
        -s \
        -name \
        -tab \
        > "$tmp_fa"
    paste "$bed" "$tmp_fa" \
        | cut -f1-6,8 \
        > "$out"
done
