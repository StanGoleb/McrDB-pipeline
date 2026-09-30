#!/bin/bash
#SBATCH -J add_closest_ref
#SBATCH -n 12
#SBATCH --mem=64G
#SBATCH -w hpc1
#SBATCH -o logs/add_closest_ref_%j.out
#SBATCH -e logs/add_closest_ref_%j.err
#
# Turn the alignments into the closest-reference call each record carries.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

M="$DATA/ipg/meta"
require "$DATA/ipg/dedup/ipg_dedup.parquet" "$RESULTS/AllVs116/mmseqsAllVs116_2.m8"
mkdir -p "$M"
python3 jobs/add_closest_ref_mmseqs.py \
  --ipg     "$DATA/ipg/dedup/ipg_dedup.parquet" \
  --mmseq   "$RESULTS/AllVs116/mmseqsAllVs116_2.m8" \
  --fasta   "$RESULTS/AllVs116/filtered_proteins.fasta" "$MCR_REFERENCE" \
  --out     "$M/ipg_dedup_closest_ref.csv" \
  --summary "$M/closest_ref_summary.csv" \
  --missing "$M/queries_missing_in_mmseqs.txt"
