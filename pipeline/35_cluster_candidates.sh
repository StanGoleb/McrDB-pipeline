#!/bin/bash
#SBATCH -J cluster_candidates
#SBATCH -w hpc2
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH -o logs/cluster_candidates_%j.out
#SBATCH -e logs/cluster_candidates_%j.err
#
# The records no family will claim, grouped among themselves. These are the
# clusters the results read as reservoirs, one of Aeromonas, one of Shewanella,
# one of Moraxella, so the step that produces them has to be reproducible.
#
# Depends on stage 34: which records count as candidates is decided by the
# thresholds, and running this against a different thresholds file gives a
# different candidate set.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail
EM="$RESULTS/extracted_metadata"
require "$EM/proteins_v2.sqlite" "$EM/family_thresholds.json"
python3 jobs/cluster_candidates.py \
  "$EM/proteins_v2.sqlite" \
  "$EM/family_thresholds.json" \
  "$RESULTS/candidates/candidate_clusters.tsv" \
  --identity 0.8 --coverage 0.8 --tmp "$TMP/cluster_candidates"
