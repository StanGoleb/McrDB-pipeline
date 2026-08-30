#!/bin/bash
#SBATCH -J fetch_parse_candidate_cds
#SBATCH -n 8
#SBATCH --mem=32G
#SBATCH -o logs/fetch_parse_candidate_cds_%j.out
#SBATCH -e logs/fetch_parse_candidate_cds_%j.err
#SBATCH -w hpc2

# CDS context around the unannotated candidates (section 4.2b), for the
# clusters whose contigs have 0-20% CDS coverage.
#
# Unlike stages 05/06 this does NOT keep the GenBank records: the shared NFS
# volume is essentially full and these records include multi-Mb chromosomes.
# Each record is fetched, parsed in memory and discarded, and only its CDS
# table is written. No distance cut-off is applied: 4.2b would otherwise rest
# on an arbitrary window, so distance to the mcr gene is computed downstream
# where the threshold can be varied and shown.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

python3 jobs/fetch_parse_candidate_cds.py
