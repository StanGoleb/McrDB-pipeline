#!/bin/bash
#SBATCH -J annotate_proteins_metgenedb
#SBATCH -n 24
#SBATCH --mem=120G
#SBATCH -w hpc1
#SBATCH -o logs/annotate_proteins_metgenedb_%j.out
#SBATCH -e logs/annotate_proteins_metgenedb_%j.err
#
# Metal resistance genes by alignment against MetGeneDB.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

PROT="$DATA/assemblies/parsed/nuccore_proteins.faa"
OUTDIR="$RESULTS/metgenedb"
require "$PROT" "$METGENEDB_DB"
mkdir -p "$OUTDIR" "$TMP/mmseqs_metgenedb"

mmseqs easy-search "$PROT" "$METGENEDB_DB" \
  "$OUTDIR/proteins_vs_metgenedb.m8" "$TMP/mmseqs_metgenedb" \
  -s 7.5 --min-seq-id 0.4 --cov-mode 1 -c 0.7 -e 1e-5 \
  --threads "${SLURM_CPUS_PER_TASK:-24}"
