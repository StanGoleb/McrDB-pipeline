#!/bin/bash
#SBATCH -n 16
#SBATCH --mem=64G
#SBATCH -J annotate_nuccore_meta
#SBATCH -o logs/annotate_nuccore_meta_%j.out
#SBATCH -e logs/annotate_nuccore_meta_%j.err
#SBATCH -w hpc3
#
# Normalise contig and source metadata: TPA flag, taxonomy, length.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

python3 jobs/annotate_nuccore_meta.py
