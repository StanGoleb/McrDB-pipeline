#!/bin/bash
#SBATCH -J parse_eggnog
#SBATCH -n 4
#SBATCH --mem=16G
#SBATCH -o logs/parse_eggnog_%j.out
#SBATCH -e logs/parse_eggnog_%j.err
#SBATCH -w hpc1

# Reduce the eggNOG output to the fields worth keeping and make them joinable.
#
# Stage 11 produces 3.2 GB of emapper annotations that no database column, figure
# or application feature reads. This turns them into one compact table keyed by
# protein accession and contig, so functional annotation is available next to the
# resistance calls instead of sitting unused on disk.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

python3 jobs/parse_eggnog.py
