#!/bin/bash
#SBATCH --job-name=split_coex
#SBATCH --output=logs/split_coex_%j.out
#SBATCH --error=logs/split_coex_%j.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G

set -euo pipefail

mkdir -p logs

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate mgr

echo "Python: $(which python)"
echo "Env: ${CONDA_DEFAULT_ENV:-unknown}"

python jobs/split_proteins_coex.py

echo "DONE: split_proteins_coex"
