#!/bin/bash
#SBATCH -J fetch_proteins
#SBATCH -n 8
#SBATCH --mem=16GB
#SBATCH -w hpc2
#SBATCH -o logs/fetch_proteins_%j.out
#SBATCH -e logs/fetch_proteins_%j.err
#
# Fetch the protein sequence of every distinct hit from stage 01.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

require "$DATA/mmseqs/raw/mcr_vs_nr.m8"
python3 jobs/fetch_proteins.py
