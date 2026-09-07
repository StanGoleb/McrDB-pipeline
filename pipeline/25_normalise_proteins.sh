#!/bin/bash
#SBATCH -J normalise_proteins
#SBATCH -n 4
#SBATCH --mem=32G
#SBATCH -o logs/normalise_proteins_%j.out
#SBATCH -e logs/normalise_proteins_%j.err
#
# Normalise host and collection date, mint the stable mcrdb_id, and prefix the
# columns by where a value comes from: src_ for the deposit, mcrdb_ for what
# this work derives.
#
# The id registry keeps assigned ids across rebuilds. Do not delete it.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

EM="$RESULTS/extracted_metadata"
require "$EM/proteins_v2.sqlite" jobs/host_normalization.csv
python jobs/refactor_transform.py \
  --in       "$EM/proteins_v2.sqlite" \
  --out      "$EM/proteins_refactored.sqlite" \
  --host-map jobs/host_normalization.csv \
  --registry "$EM/mcrdb_id_registry.tsv"
