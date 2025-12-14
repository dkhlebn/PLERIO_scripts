#!/usr/bin/env bash
set -euo pipefail

IN_DIR="/mnt/scratch/users/dkhlebn/RPI_ML/ctrl_BAM"
OUT_DIR="/mnt/scratch/users/dkhlebn/RPI_ML/ctrl_featCnt"

GTF="./hg38.GR49.gtf"

mkdir -p "$OUT_DIR"
for bam in `ls "$IN_DIR"/*.ctrl.bam`; do
    base=$(basename "$bam")
    protein=${base%.ctrl.bam}
    echo "=== Processing ${protein} ==="

    srt="$IN_DIR/${protein}.ctrl.srt.bam"

    samtools sort -@ 4 -o "$srt" "$bam"
    samtools index -@ 4 "$srt"

    out="$OUT_DIR/${protein}.cnts.txt"
    echo "  Counting → $out"

    featureCounts \
        -T 4 \
        -a "$GTF" \
        -o "$out" \
        "$srt"
done
