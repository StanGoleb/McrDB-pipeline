#!/bin/bash
#SBATCH -J split_proteins
#SBATCH --cpus-per-task=20
#SBATCH --mem=120G
#SBATCH -o logs/split_proteins_%j.out
#SBATCH -e logs/split_proteins_%j.err
#
# Shard the CDS translations into batches, one list per annotation array task.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

require "$DATA/assemblies/parsed/nuccore_proteins.faa"
python3 jobs/split_proteins.py
