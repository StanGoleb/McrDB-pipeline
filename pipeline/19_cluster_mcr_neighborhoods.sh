#!/bin/bash
#SBATCH -J mcr_neighborhoods
#SBATCH -w hpc2
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH -o logs/neighborhoods_%j.out
#SBATCH -e logs/neighborhoods_%j.err
#
# Superseded first pass at neighbourhood grouping, kept for provenance.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

python3 jobs/cluster_mcr_neighborhoods.py
