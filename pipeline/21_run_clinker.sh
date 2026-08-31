#!/bin/bash
#SBATCH -J clinker
#SBATCH -w hpc2
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH -o logs/clinker_%j.out
#SBATCH -e logs/clinker_%j.err
#
# Superseded per-type clinker comparison, kept for provenance.

source config.sh && source "$CONDA_SH"
set -e
ND="$MGR_ROOT/data/results/neighborhoods"

# 2a: build per-type representative GenBank slices (Biopython lives in mgr).
conda activate mgr
python3 jobs/make_locus_genbank.py

# 2b: clinker comparison across the neighbourhood-type representatives.
conda activate clinkerg
clinker "$ND"/clinker_gb/*.gb -p "$ND/clinker_neighborhoods.html" -o "$ND/clinker_alignments.csv" -j "$SLURM_CPUS_PER_TASK"
echo "clinker output: $ND/clinker_neighborhoods.html"
