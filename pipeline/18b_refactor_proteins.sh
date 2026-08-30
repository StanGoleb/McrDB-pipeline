#!/bin/bash
#SBATCH -J refactor_proteins
#SBATCH -n 4
#SBATCH --mem=32G
#SBATCH -o logs/refactor_%j.out
#SBATCH -e logs/refactor_%j.err

# MCRDB data-model refactor stage: dedup + normalize (host/date) + stable mcrdb_id
# + src_/mcrdb_/<tool>_ column prefixes. Reads proteins_v2.sqlite (output of
# 18_build_sqlite_db.sh) and writes proteins_refactored.sqlite, which contains:
#   - table `proteins`              : the refactored, deduped, prefixed records
#   - table `proteins_genome_link`  : compatibility view for build_genome_database.py
# The id registry persists assigned MCRDB-… ids across refreshes — DO NOT delete it.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

python jobs/refactor_transform.py \
  --in  data/results/extracted_metadata/proteins_v2.sqlite \
  --out data/results/extracted_metadata/proteins_refactored.sqlite \
  --host-map jobs/host_normalization.csv \
  --registry data/results/extracted_metadata/mcrdb_id_registry.tsv
