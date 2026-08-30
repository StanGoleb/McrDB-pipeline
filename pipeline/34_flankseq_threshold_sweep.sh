#!/bin/bash
#SBATCH -J flank_sweep
#SBATCH -w hpc2
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH -o logs/flank_sweep_%j.out
#SBATCH -e logs/flank_sweep_%j.err

# Does the neighbourhood grouping depend on the clustering threshold?
#
# Stage 23 clusters the flanking proteins at 50% identity over 80% coverage, and
# stage 23b groups the resulting orthologue sets at Jaccard 0.5. Both numbers are
# conventions rather than measurements, so this re-runs the whole chain across a
# range of them and reports how the answer moves. A result that holds across the
# range does not rest on the threshold; one that does not has to be reported as
# a choice.
#
# Run this AFTER stage 23, not alongside it. It reads flank_proteins.faa, so a
# sweep started before stage 23 rewrites that file measures the previous window
# and quietly describes data that is no longer shipped: that is how the published
# table came to report 4,703 arrangements against the 6,109 the database holds.
#
# The counts here are not directly comparable with the ones in the database.
# group_neighborhoods.py runs a further merge over groups whose seeds clear the
# threshold against each other, which this does not, so use this table for how
# the answer MOVES with the thresholds, not for the group count itself.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e
FS="$MGR_ROOT/data/results/neighborhoods/flankseq"
[ -s "$FS/flank_proteins.faa" ] || { echo "missing $FS/flank_proteins.faa - run 23_flankseq_cluster.sh first"; exit 1; }
[ "$FS/flank_proteins.faa" -ot "$FS/clust_cluster.tsv" ] || echo "note: flank_proteins.faa is newer than the stage-23 clustering; make sure stage 23 has finished"
SW="$MGR_ROOT/data/results/neighborhoods/sweep"
mkdir -p "$SW"

echo -e "min_seq_id\tcoverage\tjaccard\tortho_groups\tarrangements\tgroups\tmulti_variant" > "$SW/sweep.tsv"

for ID in 0.3 0.4 0.5 0.6 0.7 0.8 0.9; do
  echo "[$(date)] clustering at identity $ID"
  rm -rf "$SW/tmp" "$SW/c_$ID"*
  mmseqs easy-cluster "$FS/flank_proteins.faa" "$SW/c_$ID" "$SW/tmp" \
    --min-seq-id "$ID" -c 0.8 --cov-mode 0 --threads "$SLURM_CPUS_PER_TASK" -v 1
  for JAC in 0.3 0.5 0.7; do
    CLUST="$SW/c_${ID}_cluster.tsv" JACCARD="$JAC" SWEEP_OUT="$SW/sweep.tsv" \
      ID_VAL="$ID" python3 jobs/sweep_group_stats.py
  done
done
echo "[$(date)] done -> $SW/sweep.tsv"
cat "$SW/sweep.tsv"
