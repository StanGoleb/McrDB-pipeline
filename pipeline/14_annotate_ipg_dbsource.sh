#!/bin/bash
#SBATCH -J annotate_ipg_dbsource
#SBATCH -n 12
#SBATCH --mem=64G
#SBATCH -o logs/annotate_ipg_dbsource_%j.out
#SBATCH -e logs/annotate_ipg_dbsource_%j.err
#SBATCH -w hpc1
#
# Tag each accession with the database it came from.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

python3 jobs/annotate_ipg_dbsource.py
