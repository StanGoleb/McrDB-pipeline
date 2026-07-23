#!/bin/bash
#SBATCH -J vcontact2
#SBATCH -w hpc2
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH -o logs/vcontact_%j.out
#SBATCH -e logs/vcontact_%j.err

source config.sh && source "$CONDA_SH"
conda activate vcontact2
set -e
VD="$MGR_ROOT/data/results/vcontact"
rm -rf "$VD/out"
vcontact2 --raw-proteins "$VD/mcr_virus_proteins.faa" \
  --proteins-fp "$VD/gene2genome.csv" \
  --rel-mode Diamond \
  --db ProkaryoticViralRefSeq207-Merged \
  --pcs-mode MCL --vcs-mode ClusterONE \
  --c1-bin "$CONDA_PREFIX/lib/cluster_one-v1.0.jar" \
  --output-dir "$VD/out" -t "$SLURM_CPUS_PER_TASK"
echo "vcontact2 done: $VD/out"
