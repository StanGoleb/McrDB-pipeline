#!/bin/bash
#SBATCH -J build_contig_cds
#SBATCH -n 4
#SBATCH --mem=48G
#SBATCH -o logs/build_contig_cds_%j.out
#SBATCH -e logs/build_contig_cds_%j.err
#SBATCH -w hpc1

# The CDS table the application renders from.
#
# This is the drawing table, not the analysis one: it keeps the CDS within
# +/-25 kb of an mcr gene, which is the span the app's gene track and its
# similar-contig comparison display. Analysis reads the untruncated table from
# stage 30 instead.
#
# Output: data/results/neighborhoods/contig_cds.tsv, merged into genomes.sqlite
# when the application database is assembled.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

python3 jobs/contig_cds.py
