#!/bin/bash
#SBATCH -J annotate_contigs_tncomp
#SBATCH --array=1-12
#SBATCH -n 2
#SBATCH --mem=8G
#SBATCH -p U22
#SBATCH -w hpc3
#SBATCH -o logs/annotate_contigs_tncomp_%a.out
#SBATCH -e logs/annotate_contigs_tncomp_%a.err
#
# Composite transposons and insertion sequences, one array task per shard of
# the contig FASTA.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

SPLIT_DIR="$DATA/assemblies/split_tncomp"
require "$SPLIT_DIR" "$TNCOMP_FINDER"
INPUT=$(ls "$SPLIT_DIR"/nuccore_contigs.*.fna | sort -V | sed -n "${SLURM_ARRAY_TASK_ID}p")
OUTDIR="$RESULTS/tncomp/$(basename "$INPUT" .fna)"
mkdir -p "$OUTDIR"
python "$TNCOMP_FINDER" -f "$INPUT" -o "$OUTDIR" -p "${SLURM_CPUS_PER_TASK:-2}" -i 90 -c 95 -g
