#!/bin/bash
#SBATCH -J annotate_contigs_mobsuite
#SBATCH -n 24
#SBATCH --mem=120G
#SBATCH -o logs/annotate_contigs_mobsuite_%j.out
#SBATCH -e logs/annotate_contigs_mobsuite_%j.err
#SBATCH -w hpc3
#
# Plasmid replicon, relaxase and mate-pair formation typing, with MOB-suite.

source config.sh && source "$CONDA_SH"
conda activate mob
set -e

OUTDIR=$MGR_ROOT/data/results/mobsuite
mkdir -p $OUTDIR

mob_recon \
  -i $MGR_ROOT/data/assemblies_3101/parsed/nuccore_contigs.fna \
  -o $OUTDIR \
  -n 24 \
  -d $MOBSUITE_DB \
  --force
