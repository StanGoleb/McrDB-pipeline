#!/bin/bash
#SBATCH -J tncomp
#SBATCH --array=1-12
#SBATCH -n 2
#SBATCH --mem=8G
#SBATCH -p U22
#SBATCH -w hpc3
#SBATCH -o logs/tncomp.log
#SBATCH -e logs/tncomp.log
#
# Transposons and insertion sequences, with TnComp_finder.

source config.sh && source "$CONDA_SH"
conda activate tncomp
set -e

ROOT=$MGR_ROOT
SPLIT_DIR=$ROOT/data/assemblies_3101/split_tncomp
OUT_BASE=$ROOT/data/results/tncomp

INPUT=$(ls $SPLIT_DIR/nuccore_contigs.*.fna | sort -V | sed -n "${SLURM_ARRAY_TASK_ID}p")
OUTDIR=$OUT_BASE/$(basename "$INPUT" .fna)

mkdir -p "$OUTDIR"

echo "===== [$(date)] START task $SLURM_ARRAY_TASK_ID on $(hostname) ====="
echo "Input:  $INPUT"
echo "Output: $OUTDIR"

python $TNCOMP_FINDER \
  -f "$INPUT" \
  -o "$OUTDIR" \
  -p 2 \
  -i 90 \
  -c 95 \
  -g

echo "===== [$(date)] END task $SLURM_ARRAY_TASK_ID ====="
