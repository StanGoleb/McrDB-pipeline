#!/bin/bash
#SBATCH -J parse_eggnog
#SBATCH -n 4
#SBATCH --mem=16G
#SBATCH -w hpc1
#SBATCH -o logs/parse_eggnog_%j.out
#SBATCH -e logs/parse_eggnog_%j.err
#
# Reduce the emapper output to one table keyed by protein accession and contig.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

require "$RESULTS/eggnog/nuccore_proteins.emapper.annotations"
python3 jobs/parse_eggnog.py
