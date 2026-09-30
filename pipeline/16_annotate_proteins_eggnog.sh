#!/bin/bash
#SBATCH -J annotate_proteins_eggnog
#SBATCH -n 8
#SBATCH --mem=64G
#SBATCH -w hpc2
#SBATCH -o logs/annotate_proteins_eggnog_%j.out
#SBATCH -e logs/annotate_proteins_eggnog_%j.err
#
# Orthology assignment and functional categories.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

INFILE="$DATA/assemblies/parsed/nuccore_proteins.faa"
OUTDIR="$RESULTS/eggnog"
require "$INFILE" "$EGGNOG_DB"
mkdir -p "$OUTDIR" "$TMP/eggnog"

emapper.py -i "$INFILE" --itype proteins -m diamond \
  --cpu "${SLURM_CPUS_PER_TASK:-8}" --dbmem --data_dir "$EGGNOG_DB" \
  --output nuccore_proteins --output_dir "$OUTDIR" --temp_dir "$TMP/eggnog" \
  --no_file_comments --override
