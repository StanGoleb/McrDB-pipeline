#!/bin/bash
#SBATCH -J metgenedb
#SBATCH -n 24
#SBATCH --mem=120G
#SBATCH -w hpc1
#SBATCH -o /nfs/users/sgol/mgr/logs/metgenedb_%j.out
#SBATCH -e /nfs/users/sgol/mgr/logs/metgenedb_%j.err

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate mgr

ROOT=/nfs/users/sgol/mgr
PROT=$ROOT/data/assemblies_3101/parsed/nuccore_proteins.faa
DB=/nfs/storage/dbs/mmseqs2_metgenedb_2023_06_21/metgenedb
OUTDIR=$ROOT/data/results/metgenedb
TMP=$ROOT/tmp/mmseqs_metgenedb

mkdir -p "$OUTDIR" "$TMP"

mmseqs easy-search "$PROT" "$DB" \
  "$OUTDIR/proteins_vs_metgenedb.m8" "$TMP" \
  -s 7.5 --min-seq-id 0.4 \
  --cov-mode 1 -c 0.7 \
  -e 1e-5 \
  --threads 24
