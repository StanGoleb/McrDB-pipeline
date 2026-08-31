#!/bin/bash
#SBATCH -J annotate_proteins_eggnog
#SBATCH -n 8
#SBATCH --mem=64G
#SBATCH -o logs/annotate_proteins_eggnog_%j.out
#SBATCH -e logs/annotate_proteins_eggnog_%j.err
#SBATCH -w hpc2

source config.sh && source "$CONDA_SH"
conda activate eggnog
set -e

INFILE=$MGR_ROOT/data/assemblies_3101/parsed/nuccore_proteins.faa
OUTDIR=$MGR_ROOT/data/results/eggnog
DBDIR=$EGGNOG_DB
TMPDIR=$MGR_ROOT/tmp/eggnog

mkdir -p "$OUTDIR" "$TMPDIR"

# Main step: homology search, then functional annotation from the hits.
emapper.py \
  -i "$INFILE" \
  --itype proteins \
  -m diamond \
  --cpu 8 \
  --dbmem \
  --data_dir "$DBDIR" \
  --output nuccore_proteins \
  --output_dir "$OUTDIR" \
  --temp_dir "$TMPDIR" \
  --no_file_comments \
  --override
