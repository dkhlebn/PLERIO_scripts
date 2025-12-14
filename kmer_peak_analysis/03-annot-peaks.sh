#!/bin/bash
set -euo pipefail

MERGED_DIR="/mnt/scratch/users/dkhlebn/RPI_ML/narrow_peaks_merged"
GTF_BED="hg38.GR49.bed"

for f in "${MERGED_DIR}"/*.peaks.merged.bed; do
    base=$(basename "$f" .peaks.merged.bed)
    out="${MERGED_DIR}/${base}.peaks.ann.bed"

    echo "Annotating $base ..."

    awk 'BEGIN{OFS="\t"} {print $1,$2,$3,".",0,$4}' "$f" \
    | bedtools intersect -a stdin -b "$GTF_BED" -wa -wb -loj -s \
    | cut -f 1,2,3,10,11,12 | awk '$1 ~ /^chr([1-9]|1[0-9]|2[0-2]|X|Y|M)$/' \
    > "$out"
    rm -f $f;
done
