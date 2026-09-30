#!/bin/bash
#SBATCH -J threshold_sweep
#SBATCH -w hpc2
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH -o logs/threshold_sweep_%j.out
#SBATCH -e logs/threshold_sweep_%j.err
#
# How far the grouping depends on the two thresholds it rests on: the identity
# at which two flanking proteins are the same gene family, and the Jaccard index
# at which two arrangements are the same group. Both are conventions, so the
# chain is repeated across a range of them and the counts reported.
#
# The counts are not comparable with the database: stage 28 also merges groups
# whose seeds clear the threshold against each other, and this does not. Read
# the table for how the answer moves, not for the group count itself.
#
# Run after stage 27. It reads flank_proteins.faa, so a sweep started while
# stage 27 is still writing that file measures the previous run.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

FS="$RESULTS/neighborhoods/flankseq"
SW="$RESULTS/neighborhoods/sweep"
require "$FS/flank_proteins.faa" "$FS/clust_cluster.tsv"
[ "$FS/flank_proteins.faa" -ot "$FS/clust_cluster.tsv" ] || echo "note: flank_proteins.faa is newer than the clustering; make sure stage 27 has finished"
mkdir -p "$SW"

printf 'min_seq_id\tcoverage\tjaccard\tortho_groups\tarrangements\tgroups\tmulti_variant\n' > "$SW/sweep.tsv"
for ID in 0.3 0.4 0.5 0.6 0.7 0.8 0.9; do
  rm -rf "$SW/tmp" "$SW/c_$ID"_*
  mmseqs easy-cluster "$FS/flank_proteins.faa" "$SW/c_$ID" "$SW/tmp" \
    --min-seq-id "$ID" -c 0.8 --cov-mode 0 --threads "${SLURM_CPUS_PER_TASK:-16}" -v 1
  for JAC in 0.3 0.5 0.7; do
    CLUST="$SW/c_${ID}_cluster.tsv" JACCARD="$JAC" SWEEP_OUT="$SW/sweep.tsv" ID_VAL="$ID" \
      python3 jobs/sweep_group_stats.py
  done
done
cat "$SW/sweep.tsv"
