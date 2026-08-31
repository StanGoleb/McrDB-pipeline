#!/bin/bash
#SBATCH -n 8
#SBATCH --mem=16GB
#SBATCH -J fetch_ipg
#SBATCH -w hpc2
#SBATCH -o logs/fetch_ipg_%j.out
#SBATCH -e logs/fetch_ipg_%j.err
#
# Fetch each protein's Identical Protein Group.
#
# This is what links one protein to every genome carrying it.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

python3 jobs/fetch_ipg.py
