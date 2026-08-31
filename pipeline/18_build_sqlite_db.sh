#!/bin/bash
#SBATCH -J proteins_sqlite
#SBATCH -n 20
#SBATCH --mem=120G
#SBATCH -o logs/proteins_sqlite_%j.out
#SBATCH -e logs/proteins_sqlite_%j.err
#
# Write the application SQLite databases.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

python jobs/build_sqlite_db.py \
  --parquet data/results/extracted_metadata/proteins_v2.parquet \
  --out data/results/extracted_metadata/proteins_v2.sqlite \
  --mmseqs data/results/AllVs116/mmseqsAllVs116_2.m8 \
  --mmseqs-out data/results/extracted_metadata/mmseqs_index.sqlite
