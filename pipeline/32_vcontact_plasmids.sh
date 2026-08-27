#!/bin/bash
#SBATCH -J vcontact_plasmid
#SBATCH -w hpc2
#SBATCH --cpus-per-task=16
#SBATCH --mem=120G
#SBATCH -o logs/vcontact_plasmid_%j.out
#SBATCH -e logs/vcontact_plasmid_%j.err

# Does mcr ever ride a phage-plasmid?
#
# Stage 22 answers the phage question for the contigs geNomad calls virus. It
# cannot answer it for phage-plasmids, which are both plasmid and phage and
# which geNomad classes as plasmid. This stage puts the large mcr plasmids into
# the same clustering against the phage reference set: one that shares protein
# content with known phages is a phage-plasmid candidate.
#
# Restricted to plasmids of at least 50 kb, because a functional phage has to
# encode capsid, portal and tail machinery and that does not fit below it, and
# dereplicated first: the large mcr replicons are near-identical across isolates
# and clustering the same plasmid thousands of times answers nothing.

source config.sh && source "$CONDA_SH"
set -e
VD="$MGR_ROOT/data/results/vcontact_plasmid"

conda activate mgr
echo "[$(date)] clustering plasmid proteins"
rm -rf "$VD/tmp" "$VD/clust"*
mmseqs easy-linclust "$VD/plasmid_proteins.faa" "$VD/clust" "$VD/tmp" \
  --min-seq-id 0.5 -c 0.8 --cov-mode 0 --threads "$SLURM_CPUS_PER_TASK" -v 1

echo "[$(date)] dereplicating plasmids"
python3 jobs/dereplicate_plasmids.py

conda activate vcontact2
echo "[$(date)] vcontact2 on the representatives"
rm -rf "$VD/out"
vcontact2 --raw-proteins "$VD/rep_proteins.faa" \
  --proteins-fp "$VD/gene2genome.csv" \
  --rel-mode Diamond \
  --db ProkaryoticViralRefSeq207-Merged \
  --pcs-mode MCL --vcs-mode ClusterONE \
  --c1-bin "$CONDA_PREFIX/lib/cluster_one-v1.0.jar" \
  --output-dir "$VD/out" -t "$SLURM_CPUS_PER_TASK"
echo "[$(date)] done: $VD/out"
