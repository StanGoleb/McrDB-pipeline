#!/bin/bash
#SBATCH -J annotate_islands_dimob
#SBATCH -n 24
#SBATCH --mem=64G
#SBATCH -w hpc1
#SBATCH -o logs/annotate_islands_dimob_%j.out
#SBATCH -e logs/annotate_islands_dimob_%j.err
#
# Genomic islands on the chromosomal contigs that carry mcr.
#
# IslandPath-DIMOB calls `use Bio::Perl;` in lib/GenomeUtils.pm, a module
# dropped in BioPerl 1.7. Nothing in it uses the module, so the import has to be
# commented out in the installed copy.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

python3 jobs/annotate_islands_dimob.py
