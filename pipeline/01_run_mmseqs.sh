#!/bin/bash
#SBATCH --job-name=mmseqs2_vs_nr
#SBATCH --partition=gpu
#SBATCH --nodelist=gpu1
#SBATCH --cpus-per-task=40
#SBATCH --mem=500GB
#SBATCH --output=/nfs/users/sgol/mgr/logs/mmseqs2_vs_nr_%j.out
#SBATCH --error=/nfs/users/sgol/mgr/logs/mmseqs2_vs_nr_%j.err

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate mgr

QUERY_DB="/nfs/users/sgol/mgr/data/mmseqs/inputs/mmseqs2_querydb"
TARGET_DB="/nfs/storage/dbs/mmseqs2_nr_2024_08_07/nr"
RESULTS_DB="/nfs/users/sgol/mgr/data/mmseqs/raw/refseq_results"
OUTPUT_DIR="/nfs/users/sgol/mgr/data/mmseqs/raw/mmseq_refseq"
TMP_DIR="/nfs/users/sgol/mgr/tmp/mmseqs2_tmp"

mmseqs search "$QUERY_DB" "$TARGET_DB" "$RESULTS_DB" "$TMP_DIR" --threads 40 -s 7.5 -e 0.001 --min-seq-id 0.5 -c 0.6 -k 0

mmseqs convertalis "$QUERY_DB" "$TARGET_DB" "$RESULTS_DB" "$OUTPUT_DIR/results_2111.m8" \
    --format-output "query,target,pident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits"
