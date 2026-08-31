#!/bin/bash
#SBATCH -n 8
#SBATCH --mem=16GB
#SBATCH -J fetch_proteins
#SBATCH -w hpc2
#SBATCH -o logs/fetch_proteins_%j.out
#SBATCH -e logs/fetch_proteins_%j.err
#
# Fetch the protein sequence of every hit from stage 01.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

python3 jobs/fetch_proteins_from_mmseqs.py
