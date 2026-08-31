#!/bin/bash
#SBATCH -n 4
#SBATCH --mem=8GB
#SBATCH -J dedup_ipg
#SBATCH -w hpc2
#SBATCH -o logs/dedup_ipg_%j.out
#SBATCH -e logs/dedup_ipg_%j.err
#
# Collapse coordinate redundancy within one physical assembly.
#
# Conservative: a GenBank row is dropped only when its RefSeq twin is present in
# the same locus, and a different assembly is a different isolate and is kept.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

python3 jobs/dedup_ipg.py
