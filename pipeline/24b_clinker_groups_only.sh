#!/bin/bash
#SBATCH -J clinker_only
#SBATCH -w hpc2
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH -o logs/clinker_only_%j.out
#SBATCH -e logs/clinker_only_%j.err
#
# Redraw the clinker figures from slices already on disk.

source config.sh && source "$CONDA_SH"
conda activate clinkerg
set -e
CG="$MGR_ROOT/data/results/clinker_groups"
n=0; fail=0
for d in "$CG"/g*/; do
  [ -d "$d" ] || continue
  gid=$(basename "$d")
  cnt=$(ls "$d"/*.gb 2>/dev/null | wc -l)
  [ "$cnt" -ge 2 ] || continue
  if clinker "$d"/*.gb -p "$CG/${gid}.html" -j "$SLURM_CPUS_PER_TASK" >/dev/null 2>&1; then n=$((n+1)); else fail=$((fail+1)); fi
done
echo "html made: $n  failed: $fail"
ls "$CG"/*.html 2>/dev/null | wc -l | sed 's/^/total html: /'
