echo -e "protein\tn_reads\tn_peaks"

basedir="/mnt/scratch/users/dkhlebn/RPI_ML"

for fc in `ls ${basedir}/ctrl_featCnt_parsed/*.symb.txt`; do
    protein=$(basename "$fc" .symb.txt)
    peaks="${basedir}/narrow_peaks_merged/${protein}.peaks.ann.bed"

    n_reads=$(awk 'NR>1 {s+=$2} END {print s+0}' "$fc")

    n_peaks=$(wc -l < "$peaks")

    echo -e "${protein}\t${n_reads}\t${n_peaks}"
done
