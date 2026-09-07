#!/bin/bash
#SBATCH -J build_proteins_sqlite
#SBATCH -n 20
#SBATCH --mem=120G
#SBATCH -o logs/build_proteins_sqlite_%j.out
#SBATCH -e logs/build_proteins_sqlite_%j.err
#
# The protein table as SQLite, plus the alignment index the application reads.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

EM="$RESULTS/extracted_metadata"
require "$EM/proteins_v2.parquet" "$RESULTS/AllVs116/mmseqsAllVs116_2.m8"
python jobs/build_sqlite_db.py \
  --parquet    "$EM/proteins_v2.parquet" \
  --out        "$EM/proteins_v2.sqlite" \
  --mmseqs     "$RESULTS/AllVs116/mmseqsAllVs116_2.m8" \
  --mmseqs-out "$EM/mmseqs_index.sqlite"
