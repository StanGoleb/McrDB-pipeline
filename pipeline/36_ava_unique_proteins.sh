#!/bin/bash
#SBATCH -J ava_unique_proteins
#SBATCH -w hpc2
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH -o logs/ava_unique_proteins_%j.out
#SBATCH -e logs/ava_unique_proteins_%j.err
#
# Distances between every pair of distinct mcr proteins. The protein table
# stores each record's distance to its nearest reference, which says nothing
# about how two records relate to each other, and the candidate chapter asks
# exactly that: whether the unclaimed records form groups of their own.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail
EM="$RESULTS/extracted_metadata"
require "$EM/proteins_refactored.sqlite"
python3 jobs/ava_unique_proteins.py \
  "$EM/proteins_refactored.sqlite" \
  "$EM/unique_ava.m8" \
  --tmp "$TMP/ava_unique"
