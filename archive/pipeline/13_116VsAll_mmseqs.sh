#!/bin/bash
#SBATCH -J mmseqs_116_vs_all
#SBATCH -n 24
#SBATCH --mem=120G
#SBATCH -o /nfs/users/sgol/mgr/logs/mmseqs_116vsall_%j.out
#SBATCH -e /nfs/users/sgol/mgr/logs/mmseqs_116vsall_%j.err
#SBATCH -w hpc2

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate mgr

set -euo pipefail

MMSEQS=${MMSEQS:-mmseqs}
TMPDIR=data/mmseqs/tmp_116VsAll
mkdir -p "$TMPDIR"

FASTA_ALL=data/results/116VsAll/unique_proteins.fasta
FASTA_116=data/results/AllVs116/ref116_proteins_real.fasta
DB_TARGET=${TMPDIR}/queryDB
DB_QUERY=${TMPDIR}/targetDB
RESULT=${TMPDIR}/resultDB
OUT_M8=data/results/116VsAll/mmseqs116VsAll.m8

# create DBs (one-liners)
$MMSEQS createdb "$FASTA_ALL" "$DB_TARGET"
$MMSEQS createdb "$FASTA_116" "$DB_QUERY"

# run search (single command) with requested params
$MMSEQS search "$DB_QUERY" "$DB_TARGET" "$RESULT" "$TMPDIR" -a -s 9.5 --min-seq-id 0.5 -c 0.8 -k 0 -e 0.001  --max-seqs 36000

# convert to tabular (m8-like)
$MMSEQS convertalis "$DB_QUERY" "$DB_TARGET" "$RESULT" "$OUT_M8" --format-output 'query,target,pident,alnlen,qstart,qend,tstart,tend,evalue,bits,qlen,tlen'

echo "MMSEQS 116-vs-all finished -> $OUT_M8"
