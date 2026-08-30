#!/bin/bash
#SBATCH -J flanklev
#SBATCH -w hpc2
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH -o logs/flanklev_%j.out
#SBATCH -e logs/flanklev_%j.err
#
# Orthologue clustering of the neighbourhood proteins at four identity levels.
#
# Stage 23 clusters once at 50% identity, which is loose enough that one cluster
# can hold genes of different function. The neighbourhood drawings colour genes
# by cluster, so the level at which two genes count as the same gene is a
# question the reader should be able to vary rather than one the pipeline
# answers once and for all. This stage produces the same clustering at 60, 70,
# 80 and 90 percent so the viewer can choose.
#
# Coverage stays at 0.8 in cov-mode 0 throughout: only the identity threshold
# moves, so the four levels differ in exactly one parameter and are comparable.
#
# Reads flank_proteins.faa from stage 23; run that first.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e
FS="$MGR_ROOT/data/results/neighborhoods/flankseq"
IN="$FS/flank_proteins.faa"

[ -s "$IN" ] || { echo "missing $IN - run 23_flankseq_cluster.sh first"; exit 1; }
echo "input proteins: $(grep -c '^>' "$IN")"

for ID in 0.60 0.70 0.80 0.90; do
  TAG="${ID#0.}"
  OUT="$FS/clust_id${TAG}"
  echo "[$(date)] clustering at --min-seq-id $ID"
  rm -rf "$FS/tmp_${TAG}" "${OUT}"*
  mmseqs easy-cluster "$IN" "$OUT" "$FS/tmp_${TAG}" \
    --min-seq-id "$ID" -c 0.8 --cov-mode 0 \
    --threads "$SLURM_CPUS_PER_TASK" -v 1
  rm -rf "$FS/tmp_${TAG}"
  echo "  id=$ID  rows=$(wc -l < "${OUT}_cluster.tsv")  clusters=$(cut -f1 "${OUT}_cluster.tsv" | sort -u | wc -l)"
done
echo "[$(date)] done"
