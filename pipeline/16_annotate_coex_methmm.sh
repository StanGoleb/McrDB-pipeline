#!/bin/bash
#SBATCH -J methmm_array
#SBATCH -w hpc2,hpc3            # Użyjmy obu nodów, żeby było 2x szybciej
#SBATCH --array=0-11            # Te same 12 workerów co wcześniej
#SBATCH --cpus-per-task=4       # 4 rdzenie na instancję
#SBATCH --mem=16G               # 16GB RAM wystarczy na mniejszy batch
#SBATCH -o logs/methmm_%a.out
#SBATCH -e logs/methmm_%a.err

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

# 1. Ścieżki (używamy tych samych list co w AMRFinderze)
LIST_ID=$(printf "%02d" $SLURM_ARRAY_TASK_ID)
MY_LIST="$MGR_ROOT/data/assemblies/split_10k_coex/list_part_${LIST_ID}"
RESULT_DIR="$MGR_ROOT/data/results/methmm_coex"
HMM_DB="$METHMM_DB"

mkdir -p "$RESULT_DIR"

# 2. Pętla po batchach
while read -r INFA; do
    BASE=$(basename "$INFA" .faa)
    OUT_TBL="${RESULT_DIR}/${BASE}_methmm.tbl"

    if [ -f "$OUT_TBL" ]; then continue; fi

    # Uruchomienie hmmsearch dla jednego batcha
    hmmsearch --cpu 4 -E 1e-5 --tblout "$OUT_TBL" "$HMM_DB" "$INFA" > /dev/null

done < "$MY_LIST"
