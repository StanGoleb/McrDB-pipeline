#!/bin/bash
#SBATCH -J build_genome_database
#SBATCH -n 20
#SBATCH --mem=120G
#SBATCH --exclude=hpc1
#SBATCH -o logs/build_genome_database_%j.out
#SBATCH -e logs/build_genome_database_%j.err
#
# Contigs, assemblies and every annotation hit, keyed to the protein records.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

EM="$RESULTS/extracted_metadata"
require "$EM/proteins_refactored.sqlite" "$DATA/assemblies/parsed/cds_features_annotated.parquet"
mkdir -p "$RESULTS/genomes"
python jobs/build_genome_database.py \
  --proteins_sqlite "$EM/proteins_refactored.sqlite" \
  --out_sqlite      "$RESULTS/genomes/genomes_v5.sqlite"
