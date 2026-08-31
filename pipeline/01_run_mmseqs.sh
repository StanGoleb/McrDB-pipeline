#!/bin/bash
#SBATCH --job-name=mmseqs2_vs_nr
#SBATCH --partition=gpu
#SBATCH --nodelist=gpu1
#SBATCH --cpus-per-task=40
#SBATCH --mem=500GB
#SBATCH --output=$MGR_ROOT/logs/mmseqs2_vs_nr_%j.out
#SBATCH --error=$MGR_ROOT/logs/mmseqs2_vs_nr_%j.err
#SBATCH -o logs/mmseqs2_vs_nr_%j.out
#SBATCH -e logs/mmseqs2_vs_nr_%j.err
#
# Search the MCR reference prototypes against NCBI nr.
#
# Defines the candidate set. The family call is made later, at stage 14, against
# the prototypes rather than against nr, so the threshold here is permissive.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

QUERY_DB="$MGR_ROOT/data/mmseqs/inputs/mmseqs2_querydb"
TARGET_DB="$NR_DB"
RESULTS_DB="$MGR_ROOT/data/mmseqs/raw/refseq_results"
OUTPUT_DIR="$MGR_ROOT/data/mmseqs/raw/mmseq_refseq"
TMP_DIR="$MGR_ROOT/tmp/mmseqs2_tmp"

mmseqs search "$QUERY_DB" "$TARGET_DB" "$RESULTS_DB" "$TMP_DIR" --threads 40 -s 7.5 -e 0.001 --min-seq-id 0.5 -c 0.6 -k 0

mmseqs convertalis "$QUERY_DB" "$TARGET_DB" "$RESULTS_DB" "$OUTPUT_DIR/results_2111.m8" \
    --format-output "query,target,pident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits"
