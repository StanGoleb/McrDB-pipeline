#!/bin/bash
#SBATCH -J metgenedb
#SBATCH -n 24
#SBATCH --mem=120G
#SBATCH -w hpc1
#SBATCH -o logs/metgenedb_%j.out
#SBATCH -e logs/metgenedb_%j.err
#
# Metal resistance genes by alignment against MetGeneDB.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

ROOT=$MGR_ROOT
PROT=$ROOT/data/assemblies_3101/parsed/nuccore_proteins.faa
DB=$METGENEDB_DB
OUTDIR=$ROOT/data/results/metgenedb
TMP=$ROOT/tmp/mmseqs_metgenedb

mkdir -p "$OUTDIR" "$TMP"

mmseqs easy-search "$PROT" "$DB" \
  "$OUTDIR/proteins_vs_metgenedb.m8" "$TMP" \
  -s 7.5 --min-seq-id 0.4 \
  --cov-mode 1 -c 0.7 \
  -e 1e-5 \
  --threads 24
