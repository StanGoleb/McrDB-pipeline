#!/bin/bash
#SBATCH -J add_closest_ref_mmseqs
#SBATCH -n 12
#SBATCH --mem=64G
#SBATCH -o logs/add_closest_ref_mmseqs_%j.out
#SBATCH -e logs/add_closest_ref_mmseqs_%j.err
#SBATCH -w hpc1
#
# Turn the stage 13 alignments into the closest-reference call each record carries.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

python3 jobs/add_closest_ref_mmseqs.py \
  --ipg data/ipg/meta/ipg_dedup_v5_w_meta.csv \
  --mmseq data/results/AllVs116/mmseqsAllVs116_2.m8 \
  --fasta data/results/AllVs116/filtered_proteins.fasta data/results/AllVs116/ref116_proteins.fasta \
  --out data/ipg/meta/ipg_dedup_v5_w_meta2_mmseq_query.csv \
  --summary data/ipg/meta/closest_ref_summary_mmseq_query.csv \
  --missing data/ipg/meta/queries_missing_in_mmseqs_query.txt
