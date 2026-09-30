#!/bin/bash
#SBATCH -J vcontact
#SBATCH -w hpc2
#SBATCH --cpus-per-task=16
#SBATCH --mem=120G
#SBATCH -o logs/vcontact_%j.out
#SBATCH -e logs/vcontact_%j.err
#
# Assign the contigs to viral taxa by shared protein content, against the
# reference phage set.
#
#   VCONTACT_TARGET=virus    (default) the contigs geNomad assigns to virus
#   VCONTACT_TARGET=plasmid  the mcr plasmids of at least PLASMID_MIN_BP.
#
# geNomad has no phage-plasmid class and assigns such a replicon to plasmid, so
# the plasmid run is what tests whether an mcr plasmid carries phage structural
# genes. It is restricted by length, because capsid, portal and tail machinery
# does not fit into a small replicon, and dereplicated first, because the large
# mcr replicons are near-identical across isolates.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

TARGET="${VCONTACT_TARGET:-virus}"
VD="$RESULTS/vcontact_$TARGET"
require "$RESULTS/genomad"
mkdir -p "$VD"

python3 jobs/vcontact_prep.py --target "$TARGET" --out "$VD"
require "$VD/proteins.faa" "$VD/gene2genome.csv"

rm -rf "$VD/out"
vcontact2 --raw-proteins "$VD/proteins.faa" \
  --proteins-fp "$VD/gene2genome.csv" \
  --rel-mode Diamond \
  --db ProkaryoticViralRefSeq207-Merged \
  --pcs-mode MCL --vcs-mode ClusterONE \
  --c1-bin "$CONDA_PREFIX/lib/cluster_one-v1.0.jar" \
  --output-dir "$VD/out" -t "${SLURM_CPUS_PER_TASK:-16}"
