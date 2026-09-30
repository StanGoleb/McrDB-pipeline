#!/bin/bash
#SBATCH -J extract_dedup_seqs
#SBATCH -n 20
#SBATCH --mem=120G
#SBATCH -w hpc2
#SBATCH -o logs/extract_dedup_seqs_%j.out
#SBATCH -e logs/extract_dedup_seqs_%j.err
#
# Pull the sequence of every deduplicated record out of the CDS translations.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

require "$DATA/ipg/dedup/ipg_dedup.parquet" "$DATA/assemblies/parsed/nuccore_proteins.faa"
python3 jobs/extract_dedup_seqs.py
