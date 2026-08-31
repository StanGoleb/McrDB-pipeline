#!/bin/bash
#SBATCH -J api_files
#SBATCH -n 4
#SBATCH --mem=16G
#SBATCH -o logs/api_files_%j.out
#SBATCH -e logs/api_files_%j.err
#
# Write the files the application reads.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

python jobs/build_api_files.py \
  --proteins data/results/extracted_metadata/proteins.parquet \
  --outdir data/results/extracted_metadata/api
