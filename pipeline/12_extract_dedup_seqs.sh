#!/bin/bash
#SBATCH -J extract_dedup_seqs
#SBATCH -n 20
#SBATCH --mem=120G
#SBATCH -o logs/extract_dedup_seqs_%j.out
#SBATCH -e logs/extract_dedup_seqs_%j.err
#SBATCH -w hpc2
#
# Collect the distinct candidate sequences.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

python3 jobs/extract_dedup_seqs.py
