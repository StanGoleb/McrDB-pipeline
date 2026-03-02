#!/bin/bash
#SBATCH -J annotate_contigs_genomad
#SBATCH -n 24
#SBATCH --mem=120G
#SBATCH -o /nfs/users/sgol/mgr/logs/annotate_contigs_genomad_%j.out
#SBATCH -e /nfs/users/sgol/mgr/logs/annotate_contigs_genomad_%j.err
#SBATCH -w hpc1

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate mgr

OUTDIR=/nfs/users/sgol/mgr/data/results/genomad
FASTA=/nfs/users/sgol/mgr/data/assemblies_3101/parsed/nuccore_contigs.fna
DB=/nfs/users/sgol/genomad_db

mkdir -p "$OUTDIR"

echo "[$(date)] Starting geNomad end-to-end..."
genomad end-to-end "$FASTA" "$OUTDIR" "$DB" --threads 24 --cleanup
echo "[$(date)] geNomad finished."
