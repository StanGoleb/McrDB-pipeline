#!/bin/bash
#SBATCH -J annotate_islands_dimob
#SBATCH -n 24
#SBATCH --mem=64G
#SBATCH -o logs/annotate_islands_dimob_%j.out
#SBATCH -e logs/annotate_islands_dimob_%j.err
#SBATCH -w hpc1

# Genomic islands around chromosomal mcr (IslandPath-DIMOB).
#
# The islandpath env was created with:
#   conda create -y -n islandpath -c bioconda -c conda-forge islandpath perl-bioperl
# and one patch was needed: lib/GenomeUtils.pm does `use Bio::Perl;`, a module
# dropped in BioPerl 1.7. Nothing in islandpath calls it, so the import is
# commented out (original kept as GenomeUtils.pm.orig).

source config.sh && source "$CONDA_SH"
conda activate islandpath
set -e

python3 jobs/annotate_islands_dimob.py
