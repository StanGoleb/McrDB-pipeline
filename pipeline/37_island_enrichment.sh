#!/bin/bash
#SBATCH -J island_enrichment
#SBATCH -w hpc2
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH -o logs/island_enrichment_%j.out
#SBATCH -e logs/island_enrichment_%j.err
#
# Share of mcr genes inside a genomic island against the share of sequence the
# islands cover, per contig-length stratum and per family. Reads the calls of
# stage 18 on the deduplicated contigs only; depends on stage 34 for the family
# thresholds that separate candidates from records placed in a family.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail
EM="$RESULTS/extracted_metadata"
require "$RESULTS/islands/islands.tsv" "$RESULTS/islands/island_targets.tsv" \
        "$RESULTS/islands/mcr_in_islands.tsv" "$EM/proteins_refactored.sqlite" \
        "$RESULTS/genomes/genomes_v5.sqlite" "$EM/family_thresholds.json"
python3 jobs/island_enrichment.py \
  "$RESULTS/islands" "$EM/proteins_refactored.sqlite" "$RESULTS/genomes/genomes_v5.sqlite" \
  "$EM/family_thresholds.json" "$RESULTS/islands/enrichment" --min-length 1000000
