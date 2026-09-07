#!/bin/bash
#SBATCH -J annotate_proteins_methmm
#SBATCH -w hpc2,hpc3
#SBATCH --array=0-11
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH -o logs/annotate_proteins_methmm_%a.out
#SBATCH -e logs/annotate_proteins_methmm_%a.err
#
# Metal resistance profiles over the same batches AMRFinderPlus reads, so the
# two annotations cover exactly the same proteins.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

MY_LIST="$DATA/assemblies/split_10k/list_part_$(printf "%02d" "$SLURM_ARRAY_TASK_ID")"
RESULT_DIR="$RESULTS/methmm"
require "$MY_LIST" "$METHMM_DB"
mkdir -p "$RESULT_DIR"

while read -r INFA; do
    OUT_TBL="$RESULT_DIR/$(basename "$INFA" .faa)_methmm.tbl"
    [ -f "$OUT_TBL" ] && continue
    hmmsearch --cpu "${SLURM_CPUS_PER_TASK:-4}" -E 1e-5 --tblout "$OUT_TBL" \
      "$METHMM_DB" "$INFA" > /dev/null
done < "$MY_LIST"
