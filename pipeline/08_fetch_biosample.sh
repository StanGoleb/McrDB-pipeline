#!/bin/bash
#SBATCH -J fetch_biosample
#SBATCH -w hpc2
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH -o logs/fetch_biosample_%j.out
#SBATCH -e logs/fetch_biosample_%j.err
#
# BioSample attributes per assembly: host, isolation source, geography,
# collection date.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

bash jobs/fetch_biosample.sh
