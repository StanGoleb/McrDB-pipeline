#!/bin/bash
#SBATCH -J protein_db
#SBATCH -n 20
#SBATCH --mem=120G
#SBATCH -o logs/protein_db_%j.out
#SBATCH -e logs/protein_db_%j.err
#
# Assemble the protein table from the records and their calls.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

# Zmiana: podmieniamy --ipg na plik wypluty przez skrypt 14!
python jobs/build_protein_database.py \
  --ipg data/ipg/meta/ipg_dedup_w_meta.csv \
  --gbdir data/nuccore/gb \
  --out data/results/extracted_metadata/proteins_v2.parquet \
  --fasta data/results/AllVs116/filtered_proteins.fasta \
  --hand_annotated data/ipg/meta/hand_annotated_proteins.csv
