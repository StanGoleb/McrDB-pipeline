#!/bin/bash
#SBATCH -J annotate_proteins_amrfinder
#SBATCH -w hpc1,hpc3
#SBATCH --array=0-11
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH -o logs/annotate_proteins_amrfinder_%a.out
#SBATCH -e logs/annotate_proteins_amrfinder_%a.err
#
# Antimicrobial resistance genes on every CDS translation.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

MY_LIST="$DATA/assemblies/split_10k/list_part_$(printf "%02d" "$SLURM_ARRAY_TASK_ID")"
RESULT_DIR="$RESULTS/amrfinder"
require "$MY_LIST" "$AMRFINDER_DB"
mkdir -p "$RESULT_DIR"

while read -r INFA; do
    OUTFILE="$RESULT_DIR/$(basename "$INFA" .faa)_amrf.tsv"
    [ -f "$OUTFILE" ] && continue          # already done, so a restart resumes
    amrfinder -p "$INFA" --database "$AMRFINDER_DB" \
      --threads "${SLURM_CPUS_PER_TASK:-4}" --output "$OUTFILE" --blast_bin "$BLAST_BIN"
done < "$MY_LIST"
