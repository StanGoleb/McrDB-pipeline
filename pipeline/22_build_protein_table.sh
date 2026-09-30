#!/bin/bash
#SBATCH -J build_protein_table
#SBATCH -n 20
#SBATCH --mem=120G
#SBATCH -o logs/build_protein_table_%j.out
#SBATCH -e logs/build_protein_table_%j.err
#
# One row per record: the family and subfamily call, the closest reference, and
# the metadata the deposit carries.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

require "$DATA/ipg/meta/ipg_dedup_closest_ref.csv" "$RESULTS/AllVs116/filtered_proteins.fasta" \
        "$DATA/assemblies/parsed/nuccore_meta.parquet"
mkdir -p "$RESULTS/extracted_metadata"
python jobs/build_protein_database.py \
  --ipg    "$DATA/ipg/meta/ipg_dedup_closest_ref.csv" \
  --nuccore_meta "$DATA/assemblies/parsed/nuccore_meta.parquet" \
  --out    "$RESULTS/extracted_metadata/proteins_v2.parquet" \
  --fasta  "$RESULTS/AllVs116/filtered_proteins.fasta" \
  --hand_annotated "$DATA/ipg/meta/hand_annotated_proteins.csv"
