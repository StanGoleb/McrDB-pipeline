#!/bin/bash
#SBATCH -J parse_gb_missing_cds
#SBATCH -n 16
#SBATCH --mem=48G
#SBATCH -o logs/parse_gb_missing_cds_%j.out
#SBATCH -e logs/parse_gb_missing_cds_%j.err
#SBATCH -w hpc1

# CDS for the mcr contigs stage 06 never parsed.
#
# Stage 06 reads data/nuccore/gb_coex only. The per-contig records under
# data/nuccore/gb are a separate tree that no parser ever touched, so 3,830 mcr
# contigs have no CDS - and the gap is concentrated in the 50 kb - 1 Mb
# chromosomal contigs, the size class where genomic islands can be called.
# Every one of those records is already on disk; this stage fetches nothing.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

python3 jobs/parse_gb_missing_cds.py
