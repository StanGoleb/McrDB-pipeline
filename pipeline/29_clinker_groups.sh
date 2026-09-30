#!/bin/bash
#SBATCH -J clinker_groups
#SBATCH -w hpc2
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH -o logs/clinker_groups_%j.out
#SBATCH -e logs/clinker_groups_%j.err
#
# One locus comparison figure per neighbourhood group.
#
#   CLINKER_MODE=top    (default) the largest CLINKER_MAX_GROUPS groups, at most
#                       CLINKER_MAX_VARIANTS variants each, which is what keeps a
#                       figure readable
#   CLINKER_MODE=full   every variant of the groups that hold more than
#                       CLINKER_MAX_VARIANTS of them
#   CLINKER_REDRAW=1    redraw from the slices already on disk, without cutting
#                       them again
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

MODE="${CLINKER_MODE:-top}"
MAX_GROUPS="${CLINKER_MAX_GROUPS:-150}"
MAX_VARIANTS="${CLINKER_MAX_VARIANTS:-30}"

if [ "$MODE" = "full" ]; then
  CG="$RESULTS/clinker_groups_full"
  SLICE_ARGS=(--out "$CG" --max-groups 0 --max-variants 0 --min-variants $((MAX_VARIANTS + 1)))
else
  CG="$RESULTS/clinker_groups"
  SLICE_ARGS=(--out "$CG" --max-groups "$MAX_GROUPS" --max-variants "$MAX_VARIANTS" --min-variants 2)
fi

if [ "${CLINKER_REDRAW:-0}" != "1" ]; then
  require "$RESULTS/neighborhoods/neighborhood_variant_map.tsv" \
          "$DATA/assemblies/parsed/cds_features_annotated.parquet"
  python3 jobs/make_group_clinker.py "${SLICE_ARGS[@]}"
fi

require "$CG"
n=0; fail=0
for d in "$CG"/g*/; do
  [ -d "$d" ] || continue
  gid=$(basename "$d")
  [ "$(ls "$d"/*.gb 2>/dev/null | wc -l)" -ge 2 ] || continue
  if clinker "$d"/*.gb -p "$CG/${gid}.html" -j "${SLURM_CPUS_PER_TASK:-16}" >/dev/null 2>&1; then
    n=$((n + 1))
  else
    fail=$((fail + 1))
  fi
done
echo "figures: $n  failed: $fail  total html: $(ls "$CG"/*.html 2>/dev/null | wc -l)"
