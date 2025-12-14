#!/bin/bash
#SBATCH --job-name=encode_readcount
#SBATCH --output=logs/encode_%a.out
#SBATCH --error=logs/encode_%a.err
#SBATCH --array=1-224
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=02:00:00

module load samtools

ARRAY_ID=$SLURM_ARRAY_TASK_ID

python3 00-2-call-encode-get-exp-depth.py $ARRAY_ID
