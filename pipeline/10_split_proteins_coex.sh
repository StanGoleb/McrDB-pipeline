#!/bin/bash
#SBATCH --job-name=split_coex
#SBATCH --output=logs/split_coex_%j.out
#SBATCH --error=logs/split_coex_%j.err
#SBATCH --cpus-per-task=20
#SBATCH --mem=120G
#SBATCH -o logs/split_proteins_%j.out
#SBATCH -e logs/split_proteins_%j.err
#
# Shard the CDS proteins into batches, one per annotation array task.

set -euo pipefail

mkdir -p logs

source config.sh && source "$CONDA_SH"
conda activate mgr

echo "Python: $(which python)"
echo "Env: ${CONDA_DEFAULT_ENV:-unknown}"

python jobs/split_proteins_coex.py

echo "DONE: split_proteins_coex"
