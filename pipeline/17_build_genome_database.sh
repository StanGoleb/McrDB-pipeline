#!/bin/bash
#SBATCH -J genome_db
#SBATCH -n 20
#SBATCH --mem=120G
#SBATCH --exclude=hpc1
#SBATCH -o logs/genome_db_%j.out
#SBATCH -e logs/genome_db_%j.err
#
# Assemble the genome tables: contigs, assemblies, annotation hits.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

# REFACTOR: build from the refactored proteins (mcrdb_id linkage via
# proteins_genome_link) into a NEW v5 file, leaving v4 intact as a fallback.
python jobs/build_genome_database.py \
  --proteins_sqlite data/results/extracted_metadata/proteins_refactored.sqlite \
  --out_sqlite data/results/genomes/genomes_v5.sqlite
