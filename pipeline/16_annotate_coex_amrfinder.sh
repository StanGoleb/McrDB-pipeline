#!/bin/bash
#SBATCH -J amr_array_coex
#SBATCH -w hpc1,hpc3            # Twoje 2 nody
#SBATCH --array=0-11            # 12 tasks, inside the MaxArraySize limit
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH -o logs/amrf_%a.out
#SBATCH -e logs/amrf_%a.err

# Environment.
source config.sh && source "$CONDA_SH"
conda activate amr_env
set -e

# Paths, and the batch list this array task is responsible for.
LIST_ID=$(printf "%02d" $SLURM_ARRAY_TASK_ID)
MY_LIST="$MGR_ROOT/data/assemblies/split_10k_coex/list_part_${LIST_ID}"
RESULT_DIR="$MGR_ROOT/data/results/amrfinder_coex"
DB="$AMRFINDER_DB"
BIN="$MGR_ROOT/tools/ncbi-blast-2.13.0+/bin"

mkdir -p "$RESULT_DIR"

# One AMRFinderPlus run per batch.
while read -r INFA; do
    BASE=$(basename "$INFA" .faa)
    OUTFILE="${RESULT_DIR}/${BASE}_amrf.tsv"

    # Skip a batch that already has output, so a restart resumes.
    if [ -f "$OUTFILE" ]; then
        continue
    fi

    # Odpalenie amrfinder
    amrfinder -p "$INFA" --database "$DB" --threads 4 --output "$OUTFILE" --blast_bin "$BIN"

done < "$MY_LIST"
