#!/bin/bash
#SBATCH -n 16
#SBATCH --mem=64GB
#SBATCH -J fetch_nuccore
#SBATCH -w hpc2
#SBATCH -o logs/fetch_nuccore_%j.out
#SBATCH -e logs/fetch_nuccore_%j.err
#
# Fetch the GenBank record of every contig carrying a candidate.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

python3 jobs/fetch_nuccore_3101_coex.py
