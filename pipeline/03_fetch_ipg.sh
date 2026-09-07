#!/bin/bash
#SBATCH -J fetch_ipg
#SBATCH -n 8
#SBATCH --mem=16GB
#SBATCH -w hpc2
#SBATCH -o logs/fetch_ipg_%j.out
#SBATCH -e logs/fetch_ipg_%j.err
#
# Fetch each protein's Identical Protein Group: what links one protein to every
# genome that carries it. The stage ends by checking that every protein it asked
# for came back, and fails if any did not.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

require "$DATA/mmseqs/processed/mmseqs_targets.faa"
python3 jobs/fetch_ipg.py
python3 checks/check_ipg_completeness.py
