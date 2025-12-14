#!/usr/bin/env bash
set -euo pipefail

IN_DIR="/mnt/scratch/users/dkhlebn/RPI_ML/narrow_peaks"
OUT_DIR="/mnt/scratch/users/dkhlebn/RPI_ML/narrow_peaks_merged"

mkdir -p "$OUT_DIR"

prefixes=$(basename -a "$IN_DIR"/*.peaks.*.bed.gz 2>/dev/null \
    | sed -E 's/\.peaks\.[0-9]+\.bed\.gz$//' | sort | uniq)

for prefix in $prefixes; do
    echo "=== Processing $prefix ==="

    files=("$IN_DIR"/"$prefix".peaks.*.bed.gz)
    out="$OUT_DIR/${prefix}.peaks.merged.bed"
    echo "  Merging ${#files[@]} files → $out"

    gunzip -c "${files[@]}" \
    | sort -k1,1 -k2,2n -k6,6 \
    | awk 'BEGIN{OFS="\t"} {print $1,$2,$3,".",0,$6}' \
    | bedtools merge -s -c 6 -o distinct -i stdin > "$out"
done
