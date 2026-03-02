#!/bin/bash
#SBATCH -J amrfinder_chunk
#SBATCH -n 6
#SBATCH --mem=32G
#SBATCH -w hpc1
#SBATCH -o /nfs/users/sgol/mgr/logs/amrf_chunk_%j.out
#SBATCH -e /nfs/users/sgol/mgr/logs/amrf_chunk_%j.err

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate amr_env
CHUNK_ID=$1

INFA=/nfs/users/sgol/mgr/data/assemblies_3101/split_amrfinder/nuccore_proteins.part_${CHUNK_ID}.faa
OUTFILE=/nfs/users/sgol/mgr/data/results/amrfinder/chunk_${CHUNK_ID}_amrf.tsv
DB=/nfs/storage/dbs/amrfinder/2025-07-16.1
BIN=/nfs/users/sgol/mgr/tools/ncbi-blast-2.13.0+/bin
amrfinder -p "$INFA" --database "$DB" --threads 6 --output "$OUTFILE" --blast_bin "$BIN"

