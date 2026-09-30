#!/bin/bash
#SBATCH -J annotate_contigs_genomad
#SBATCH -n 24
#SBATCH --mem=120G
#SBATCH -w hpc1
#SBATCH -o logs/annotate_contigs_genomad_%j.out
#SBATCH -e logs/annotate_contigs_genomad_%j.err
#
# Chromosome, plasmid or virus per contig. Runs on the contigs that carry mcr.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

FASTA="$DATA/assemblies/parsed/nuccore_contigs.fna"
OUTDIR="$RESULTS/genomad"
require "$FASTA" "$GENOMAD_DB"
mkdir -p "$OUTDIR"
genomad end-to-end "$FASTA" "$OUTDIR" "$GENOMAD_DB" --threads "${SLURM_CPUS_PER_TASK:-24}" --cleanup
