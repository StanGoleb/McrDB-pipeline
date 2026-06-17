#!/bin/bash
#SBATCH -J mmseqs_all_vs_all
#SBATCH -n 24
#SBATCH --mem=120G
#SBATCH -o /nfs/users/sgol/mgr/logs/mmseqs_allvsall_%j.out
#SBATCH -e /nfs/users/sgol/mgr/logs/mmseqs_allvsall_%j.err
#SBATCH -w hpc2

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate mgr

set -euo pipefail

MMSEQS=${MMSEQS:-mmseqs}
TMPDIR=data/mmseqs/tmp_allvsall
mkdir -p "$TMPDIR"

FASTA_ALL=data/results/AllVs116/filtered_proteins.fasta
#FASTA_116=data/results/AllVs116/ref116_proteins.fasta
DB_QUERY=${TMPDIR}/queryDB
DB_TARGET=${TMPDIR}/targetDB
RESULT=${TMPDIR}/resultDB
OUT_M8=data/results/AllVsAll/mmseqsAllVsAll.m8

# create DBs (one-liners)
$MMSEQS createdb "$FASTA_ALL" "$DB_QUERY"
$MMSEQS createdb "$FASTA_ALL" "$DB_TARGET"

# run search (single command) with requested params
$MMSEQS search "$DB_QUERY" "$DB_TARGET" "$RESULT" "$TMPDIR" -s 9.5 --min-seq-id 0.5 -c 0.8 -k 0 -e 0.001

# convert to tabular (m8-like)
$MMSEQS convertalis "$DB_QUERY" "$DB_TARGET" "$RESULT" "$OUT_M8" --format-output 'query,target,pident,alnlen,qstart,qend,tstart,tend,evalue,bits,qlen,tlen'

echo "MMSEQS all-vs-all finished -> $OUT_M8"
