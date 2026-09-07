#!/bin/bash
#SBATCH -J fetch_nuccore
#SBATCH -n 16
#SBATCH --mem=64GB
#SBATCH -w hpc2
#SBATCH -o logs/fetch_nuccore_%j.out
#SBATCH -e logs/fetch_nuccore_%j.err
#
# Fetch the GenBank record of every contig that carries a candidate, and of the
# other contigs of the assemblies those sit in. The stage ends by checking that
# every contig in the deduplicated set is on disk, and fails if any is not.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

require "$DATA/ipg/dedup/ipg_dedup.parquet"
python3 jobs/fetch_nuccore.py
python3 checks/check_nuccore_completeness.py
