#!/bin/bash
#SBATCH -J cluster_flank_proteins
#SBATCH -w hpc2
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH -o logs/cluster_flank_proteins_%j.out
#SBATCH -e logs/cluster_flank_proteins_%j.err
#
# Collect the proteins flanking every mcr gene and cluster them into gene
# families by sequence, at five identity levels. 0.5 is what the grouping uses;
# the other four let the drawings be redrawn at a stricter definition of "the
# same gene". Coverage stays at 0.8 throughout, so the levels differ in exactly
# one parameter.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

FS="$RESULTS/neighborhoods/flankseq"
require "$DATA/ipg/dedup/ipg_dedup.parquet" "$DATA/nuccore/gb"
mkdir -p "$FS"

python3 jobs/flank_proteins_from_gb.py
IN="$FS/flank_proteins.faa"
require "$IN"
echo "flank proteins: $(grep -c '^>' "$IN")"

for ID in 0.50 0.60 0.70 0.80 0.90; do
  if [ "$ID" = "0.50" ]; then OUT="$FS/clust"; TMPD="$FS/tmp"; else OUT="$FS/clust_id${ID#0.}"; TMPD="$FS/tmp_${ID#0.}"; fi
  rm -rf "$TMPD" "${OUT}"_*
  mmseqs easy-cluster "$IN" "$OUT" "$TMPD" \
    --min-seq-id "$ID" -c 0.8 --cov-mode 0 --threads "${SLURM_CPUS_PER_TASK:-16}" -v 1
  rm -rf "$TMPD"
  echo "  id=$ID  rows=$(wc -l < "${OUT}_cluster.tsv")  families=$(cut -f1 "${OUT}_cluster.tsv" | sort -u | wc -l)"
done
