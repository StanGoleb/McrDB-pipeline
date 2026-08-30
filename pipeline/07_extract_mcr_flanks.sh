#!/bin/bash
#SBATCH -n 20
#SBATCH --mem=120GB
#SBATCH -J extract_mcr_flanks
#SBATCH -w hpc2
#SBATCH -o logs/extract_mcr_flanks_%j.out
#SBATCH -e logs/extract_mcr_flanks_%j.err

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

python3 jobs/extract_mcr_flanks.py
