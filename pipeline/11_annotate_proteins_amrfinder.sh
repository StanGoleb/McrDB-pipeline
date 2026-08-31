#!/bin/bash
#SBATCH -J amrfinder_chunk
#SBATCH -n 6
#SBATCH --mem=32G
#SBATCH -w hpc1
#SBATCH -o logs/amrf_chunk_%j.out
#SBATCH -e logs/amrf_chunk_%j.err
#
# Antimicrobial resistance genes on the CDS proteins, with AMRFinderPlus.

source config.sh && source "$CONDA_SH"
conda activate amr_env
set -e
CHUNK_ID=$1

INFA=$MGR_ROOT/data/assemblies_3101/split_amrfinder/nuccore_proteins.part_${CHUNK_ID}.faa
OUTFILE=$MGR_ROOT/data/results/amrfinder/chunk_${CHUNK_ID}_amrf.tsv
DB=$AMRFINDER_DB
BIN=$MGR_ROOT/tools/ncbi-blast-2.13.0+/bin
amrfinder -p "$INFA" --database "$DB" --threads 6 --output "$OUTFILE" --blast_bin "$BIN"

