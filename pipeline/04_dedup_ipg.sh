#!/bin/bash
#SBATCH -n 4
#SBATCH --mem=8GB
#SBATCH -J dedup_ipg
#SBATCH -w hpc2
#SBATCH -o logs/dedup_ipg_%j.out
#SBATCH -e logs/dedup_ipg_%j.err

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

python3 jobs/dedup_ipg.py
