#!/bin/bash
#SBATCH -J biosample
#SBATCH -w hpc2
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH -o logs/biosample_%j.out
#SBATCH -e logs/biosample_%j.err
# Enriches every mcr assembly with its BioSample attributes (host, isolation
# source, geography, collection date) via NCBI datasets, filling the metadata
# gap the earlier thesis flagged as future work.
cd $SLURM_SUBMIT_DIR 2>/dev/null || cd "$(dirname "$0")/.."
set -e
bash jobs/fetch_biosample.sh
