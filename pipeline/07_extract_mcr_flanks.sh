#!/bin/bash
#SBATCH -J extract_mcr_flanks
#SBATCH -n 20
#SBATCH --mem=120GB
#SBATCH -w hpc2
#SBATCH -o logs/extract_mcr_flanks_%j.out
#SBATCH -e logs/extract_mcr_flanks_%j.err
#
# Mark the mcr CDS in the CDS table and cut FLANK_BP either side of each one.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

require "$DATA/ipg/dedup/ipg_dedup.parquet" "$DATA/assemblies/parsed/cds_features.parquet"
python3 jobs/extract_mcr_flanks.py
