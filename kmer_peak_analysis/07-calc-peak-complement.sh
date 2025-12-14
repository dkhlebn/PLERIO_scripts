#!/usr/bin/env bash
set -euo pipefail

GENE_BED="./hg38.GR49.bed"
PEAK_DIR="/mnt/scratch/users/dkhlebn/RPI_ML/peaks_processed"
OUT_DIR="/mnt/scratch/users/dkhlebn/RPI_ML/peaks_complement"
GENOME_FA="./GRCh38.p14.primary.fna"

mkdir -p "$OUT_DIR"
for peak in "$PEAK_DIR"/*.bed; do
    base=$(basename "$peak" .bed)
    echo " ==== Processing $base ===="

    compeaks_bed="${OUT_DIR}/${base}.inpeaks.bed"
    outpeaks_bed="${OUT_DIR}/${base}.outpeaks.bed"
    bed6_file="${OUT_DIR}/${base}.bed6.tmp"
    seq_file="${OUT_DIR}/${base}.seq.tmp"

    # 1) subtract peaks from genes (get complement)
    bedtools intersect -a "$GENE_BED" -b "$peak" -wb -wa -s \
    | awk '$4 == $10 {print}' | cut -f 1-6 | uniq \
    | bedtools sort -i stdin \
    | bedtools subtract -a stdin -b "$peak" -s > "$compeaks_bed"
    bedtools intersect -a "$GENE_BED" -b "$peak" -v -s > "$outpeaks_bed"


    # 2) fetch fasta sequence as a column
    bedtools getfasta -fi "$GENOME_FA" -bed "$compeaks_bed" -s -tab > "${compeaks_bed}.fa"
    bedtools getfasta -fi "$GENOME_FA" -bed "$outpeaks_bed" -s -tab > "${outpeaks_bed}.fa"

    awk -F'\t' 'BEGIN{OFS="\t"} {print $1,$2,$3,$4,$5,$6}' "$compeaks_bed" > "$bed6_file"
    awk -F'\t' '{print $2}' "${compeaks_bed}.fa" > "$seq_file"
    paste "$bed6_file" "$seq_file" > "${compeaks_bed}"

    awk -F'\t' 'BEGIN{OFS="\t"} {print $1,$2,$3,$4,$5,$6}' "$outpeaks_bed" > "$bed6_file"
    awk -F'\t' '{print $2}' "${outpeaks_bed}.fa" > "$seq_file"
    paste "$bed6_file" "$seq_file" > "${outpeaks_bed}"
    rm -f "$bed6_file" "$seq_file" "${compeaks_bed}.fa" "${outpeaks_bed}.fa"
done
