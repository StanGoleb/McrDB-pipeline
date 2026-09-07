#!/bin/bash
#SBATCH -J group_neighborhoods
#SBATCH -w hpc2
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH -o logs/group_neighborhoods_%j.out
#SBATCH -e logs/group_neighborhoods_%j.err
#
# Reduce each locus to the set of gene families around it, collapse identical
# sets into arrangements, and group arrangements that share at least
# NEIGHBOURHOOD_JACCARD of their content.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

FS="$RESULTS/neighborhoods/flankseq"
require "$FS/clust_cluster.tsv" "$FS/flank_meta.tsv"
python3 jobs/group_neighborhoods.py
