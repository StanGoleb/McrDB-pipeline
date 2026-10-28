#!/bin/bash
#SBATCH -J search_nr
#SBATCH -p gpu
#SBATCH -w gpu1
#SBATCH --cpus-per-task=40
#SBATCH --mem=500GB
#SBATCH -o logs/search_nr_%j.out
#SBATCH -e logs/search_nr_%j.err
#
# Search the mcr reference proteins against NCBI nr. A hit is kept at 60%
# identity or more over at least 90% of both proteins (cov-mode 0); the family
# call is made later, against the reference proteins.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

require "$MCR_REFERENCE" "$NR_DB"
QUERY_DB="$DATA/mmseqs/inputs/reference_db"
RESULT_DB="$DATA/mmseqs/raw/nr_results"
OUT_M8="$DATA/mmseqs/raw/mcr_vs_nr.m8"
mkdir -p "$(dirname "$QUERY_DB")" "$(dirname "$OUT_M8")" "$TMP/mmseqs_nr"

mmseqs createdb "$MCR_REFERENCE" "$QUERY_DB"
mmseqs search "$QUERY_DB" "$NR_DB" "$RESULT_DB" "$TMP/mmseqs_nr" \
    --threads "${SLURM_CPUS_PER_TASK:-40}" -s 7.5 -e 0.001 --min-seq-id 0.6 -c 0.9 -k 0
mmseqs convertalis "$QUERY_DB" "$NR_DB" "$RESULT_DB" "$OUT_M8" \
    --format-output "query,target,pident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits"
wc -l < "$OUT_M8" | sed 's/^/alignments: /'
