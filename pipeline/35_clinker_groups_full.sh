#!/bin/bash
#SBATCH -J clinker_full
#SBATCH -w hpc2
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH -o logs/clinker_full_%j.out
#SBATCH -e logs/clinker_full_%j.err

# Uncapped clinker figures for the twenty groups stage 24 truncates.
#
# Stage 24 draws up to thirty variants per group so the usual figure stays
# readable. Twenty groups hold more than that, the largest 317, and for those the
# standard figure is a sample of the group rather than the group. These figures
# are large on purpose: the counts in the text are over every variant, and this
# is what every variant looks like.

source config.sh && source "$CONDA_SH"
set -e
CG="$MGR_ROOT/data/results/clinker_groups_full"

conda activate mgr
echo "[$(date)] slicing every variant for the large groups"
python3 jobs/make_group_clinker_full.py

conda activate clinkerg
echo "[$(date)] running clinker"
n=0
for d in "$CG"/g*/; do
  [ -d "$d" ] || continue
  gid=$(basename "$d")
  cnt=$(ls "$d"/*.gb 2>/dev/null | wc -l)
  [ "$cnt" -ge 2 ] || continue
  echo "  $gid: $cnt variants"
  clinker "$d"/*.gb -p "$CG/${gid}.html" -j "$SLURM_CPUS_PER_TASK" >/dev/null 2>&1 && n=$((n+1))
done
echo "[$(date)] uncapped figures: $n"
