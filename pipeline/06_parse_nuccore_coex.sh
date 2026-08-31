#!/bin/bash
#SBATCH -n 24
#SBATCH --mem=120GB
#SBATCH -J parse_nuccore_coex
#SBATCH -w hpc1
#SBATCH -o logs/parse_nuccore_coex_%j.out
#SBATCH -e logs/parse_nuccore_coex_%j.err
#
# Parse contig metadata and CDS out of the fetched GenBank records.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

python3 jobs/parse_nuccore_coex.py
