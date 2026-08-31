#!/bin/bash
#SBATCH -J clinker_groups
#SBATCH -w hpc2
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH -o logs/clinker_groups_%j.out
#SBATCH -e logs/clinker_groups_%j.err
#
# One clinker comparison figure per neighbourhood group.

source config.sh && source "$CONDA_SH"
set -e
CG="$MGR_ROOT/data/results/clinker_groups"

conda activate mgr
echo "[$(date)] slicing representative GenBank per group"
python3 jobs/make_group_clinker.py

conda activate clinkerg
echo "[$(date)] running clinker per group"
n=0
for d in "$CG"/g*/; do
  [ -d "$d" ] || continue
  gid=$(basename "$d")
  cnt=$(ls "$d"/*.gb 2>/dev/null | wc -l)
  [ "$cnt" -ge 2 ] || continue
  clinker "$d"/*.gb -p "$CG/${gid}.html" -j "$SLURM_CPUS_PER_TASK" >/dev/null 2>&1 && n=$((n+1))
done
echo "[$(date)] clinker html made: $n"
ls "$CG"/*.html 2>/dev/null | wc -l | sed 's/^/total html: /'
