#!/bin/bash
#SBATCH -J dedup
#SBATCH -n 4
#SBATCH --mem=16GB
#SBATCH -w hpc2
#SBATCH -o logs/dedup_%j.out
#SBATCH -e logs/dedup_%j.err
#
# One row per observation. The rules and what they do not catch are in the
# README; the script prints the count each rule removed.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

require "$DATA/ipg/raw/ipg_full.parquet"
python3 jobs/dedup.py \
  --in  "$DATA/ipg/raw/ipg_full.parquet" \
  --out "$DATA/ipg/dedup/ipg_dedup.parquet"
