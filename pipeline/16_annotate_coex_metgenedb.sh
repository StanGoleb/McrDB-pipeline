#!/bin/bash
#SBATCH -J metgenedb_coex
#SBATCH -n 24
#SBATCH --mem=120G
#SBATCH -w hpc2
#SBATCH -o logs/metgenedb_%j.out
#SBATCH -e logs/metgenedb_%j.err
#
# MetGeneDB over the co-occurring contigs, at the stage 11 thresholds.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

ROOT=$MGR_ROOT
PROT=$ROOT/data/assemblies/parsed_coex/nuccore_proteins.faa
DB=$METGENEDB_DB
OUTDIR=$ROOT/data/results/metgenedb_coex
TMP=$ROOT/tmp/mmseqs_metgenedb_coex

mkdir -p "$OUTDIR" "$TMP"

mmseqs easy-search "$PROT" "$DB" \
  "$OUTDIR/proteins_vs_metgenedb.m8" "$TMP" \
  -s 7.5 --min-seq-id 0.4 \
  --cov-mode 1 -c 0.7 \
  -e 1e-5 \
  --threads 24
