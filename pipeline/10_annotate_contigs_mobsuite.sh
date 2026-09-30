#!/bin/bash
#SBATCH -J annotate_contigs_mobsuite
#SBATCH -n 24
#SBATCH --mem=120G
#SBATCH -w hpc3
#SBATCH -o logs/annotate_contigs_mobsuite_%j.out
#SBATCH -e logs/annotate_contigs_mobsuite_%j.err
#
# Plasmid replicon, relaxase and mate-pair formation typing.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

FASTA="$DATA/assemblies/parsed/nuccore_contigs.fna"
OUTDIR="$RESULTS/mobsuite"
require "$FASTA" "$MOBSUITE_DB"
mkdir -p "$OUTDIR"
mob_recon -i "$FASTA" -o "$OUTDIR" -n "${SLURM_CPUS_PER_TASK:-24}" -d "$MOBSUITE_DB" --force
