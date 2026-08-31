#!/bin/bash
#SBATCH -J annotate_contigs_genomad
#SBATCH -n 24
#SBATCH --mem=120G
#SBATCH -o logs/annotate_contigs_genomad_%j.out
#SBATCH -e logs/annotate_contigs_genomad_%j.err
#SBATCH -w hpc1
#
# Chromosome, plasmid or virus per contig, with geNomad.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

OUTDIR=$MGR_ROOT/data/results/genomad
FASTA=$MGR_ROOT/data/assemblies_3101/parsed/nuccore_contigs.fna
DB=$GENOMAD_DB

mkdir -p "$OUTDIR"

echo "[$(date)] Starting geNomad end-to-end..."
genomad end-to-end "$FASTA" "$OUTDIR" "$DB" --threads 24 --cleanup
echo "[$(date)] geNomad finished."
