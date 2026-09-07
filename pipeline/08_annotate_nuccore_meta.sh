#!/bin/bash
#SBATCH -J annotate_nuccore_meta
#SBATCH -n 16
#SBATCH --mem=64G
#SBATCH -w hpc3
#SBATCH -o logs/annotate_nuccore_meta_%j.out
#SBATCH -e logs/annotate_nuccore_meta_%j.err
#
# Add taxonomy and the Third Party Annotation flag to the contig metadata.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

require "$DATA/assemblies/parsed/nuccore_meta.parquet" "$DATA/ipg/dedup/ipg_dedup.parquet"
python3 jobs/annotate_nuccore_meta.py
