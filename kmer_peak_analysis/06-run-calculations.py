




python3 06-kmer-in-ctrl.py --counts /mnt/scratch/users/dkhlebn/RPI_ML/ctrl_featCnt_parsed/DDX42.K562.symb.txt \
                           --mapping ensg2symb.txt --gtf_bed hg38.GR49.bed --genome GRCh38.p14.primary.fna \
                           --importance K562_singleprot_linreg_weights.json --protein DDX42 \
                           --outcsv DDX42.K562.csv --topn 25
