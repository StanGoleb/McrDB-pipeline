#!/bin/bash
#SBATCH -J parse_nuccore
#SBATCH -n 24
#SBATCH --mem=120GB
#SBATCH -w hpc1
#SBATCH -o logs/parse_nuccore_%j.out
#SBATCH -e logs/parse_nuccore_%j.err
#
# Read every fetched GenBank record once: contig metadata, the CDS table, the
# CDS translations the annotation stages search, and the contig sequences for
# the contigs that carry mcr.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

require "$DATA/nuccore/gb" "$DATA/ipg/dedup/ipg_dedup.parquet"
python3 jobs/parse_nuccore.py
