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
# The grouping is stage 28's own, on the same deduplicated contigs, so the row
# at identity 0.5 and Jaccard 0.5 reproduces the database. All flanking proteins
# are clustered, twins included: a twin adds an identical sequence, which joins
# the cluster of its copy and changes no family.
#
# Run after stages 27 and 23. It reads flank_proteins.faa, so a sweep started
# while stage 27 is still writing that file measures the previous run.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

FS="$RESULTS/neighborhoods/flankseq"
SW="$RESULTS/neighborhoods/sweep"
export PROTEINS_DB="$RESULTS/extracted_metadata/proteins_refactored.sqlite"
require "$FS/flank_proteins.faa" "$FS/clust_cluster.tsv" "$FS/flank_meta.tsv" "$PROTEINS_DB"
[ "$FS/flank_proteins.faa" -ot "$FS/clust_cluster.tsv" ] || echo "note: flank_proteins.faa is newer than the clustering; make sure stage 27 has finished"
mkdir -p "$SW"

printf 'min_seq_id\tcoverage\tjaccard\tcontigs\tgene_families\tarrangements\tgroups\tmulti_arrangement\n' > "$SW/sweep.tsv"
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
