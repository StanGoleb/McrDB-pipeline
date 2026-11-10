#!/bin/bash
#SBATCH -J family_thresholds
#SBATCH -w hpc2
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH -o logs/family_thresholds_%j.out
#SBATCH -e logs/family_thresholds_%j.err
#
# The identity a candidate has to clear to be called a member of a family.
# Taken from the spread of that family's own records and floored at its
# similarity to the closest family that is not its own, so a threshold can
# never reach into the neighbour and claim its records.
#
# Runs on the built protein table, because the spread is a property of the
# records, not of the references.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail
EM="$RESULTS/extracted_metadata"
require "$EM/proteins_refactored.sqlite" "$RESULTS/AllVs116/homologyMatrix.json"
python3 jobs/family_thresholds.py \
  "$EM/proteins_refactored.sqlite" \
  "$RESULTS/AllVs116/homologyMatrix.json" \
  "$EM/family_thresholds.json" \
  --statistic min
