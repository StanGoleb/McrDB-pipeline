#!/bin/bash
#SBATCH -J build_contig_cds
#SBATCH -n 4
#SBATCH --mem=48G
#SBATCH -w hpc1
#SBATCH -o logs/build_contig_cds_%j.out
#SBATCH -e logs/build_contig_cds_%j.err
#
# The CDS the application draws: everything within CDS_WINDOW bp of an mcr gene
# on a contig that carries one. Wider than the neighbourhood window, because the
# gene track shows context around the locus the analysis measures.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

require "$DATA/assemblies/parsed/cds_features_annotated.parquet"
python3 jobs/contig_cds.py
