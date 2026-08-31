#!/bin/bash
#SBATCH -J flankseq
#SBATCH -w hpc2
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH -o logs/flankseq_%j.out
#SBATCH -e logs/flankseq_%j.err
#
# Cluster the flanking proteins into gene families by sequence.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e
FS="$MGR_ROOT/data/results/neighborhoods/flankseq"

echo "[$(date)] 1/2 extract flank protein sequences from gb/"
python3 jobs/flank_proteins_from_gb.py

echo "[$(date)] 2/2 mmseqs easy-cluster (sequence-based orthologues)"
rm -rf "$FS/tmp" "$FS/clust"*
mmseqs easy-cluster "$FS/flank_proteins.faa" "$FS/clust" "$FS/tmp" \
  --min-seq-id 0.5 -c 0.8 --cov-mode 0 --threads "$SLURM_CPUS_PER_TASK" -v 1
echo "[$(date)] done"
grep -c "^>" "$FS/flank_proteins.faa" | sed 's/^/flank proteins: /'
wc -l < "$FS/clust_cluster.tsv" | sed 's/^/cluster rows: /'
