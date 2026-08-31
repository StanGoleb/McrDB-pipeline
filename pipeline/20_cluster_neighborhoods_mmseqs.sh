#!/bin/bash
#SBATCH -J nbh_mmseqs
#SBATCH -w hpc2
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH -o logs/nbh_mmseqs_%j.out
#SBATCH -e logs/nbh_mmseqs_%j.err
#
# Superseded second pass at neighbourhood grouping, kept for provenance.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

ND="$MGR_ROOT/data/results/neighborhoods"

echo "[$(date)] 1/3 extract flank proteins"
python3 jobs/nbh_extract_flank_proteins.py

echo "[$(date)] 2/3 mmseqs easy-cluster flank proteins"
rm -rf "$ND/tmp" "$ND/clust"*
mmseqs easy-cluster "$ND/flank_proteins.faa" "$ND/clust" "$ND/tmp" \
  --min-seq-id 0.5 -c 0.8 --cov-mode 0 --threads "$SLURM_CPUS_PER_TASK" -v 1

echo "[$(date)] 3/3 rebuild neighbourhood signatures over orthologue clusters"
python3 jobs/nbh_recluster.py
echo "[$(date)] done"
