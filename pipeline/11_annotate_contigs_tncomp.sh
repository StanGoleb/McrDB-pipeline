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
# Composite transposons and insertion sequences. Each array task carves its own
# share of the contigs out of the FASTA, so the tasks share no file and there is
# nothing to shard beforehand.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

FASTA="$DATA/assemblies/parsed/nuccore_contigs.fna"
require "$FASTA" "$TNCOMP_FINDER"
N="${SLURM_ARRAY_TASK_COUNT:-1}"
I="${SLURM_ARRAY_TASK_ID:-1}"
SHARD="$TMP/tncomp/shard_${I}.fna"
OUTDIR="$RESULTS/tncomp/shard_${I}"
mkdir -p "$(dirname "$SHARD")" "$OUTDIR"

awk -v n="$N" -v i="$I" '/^>/ {rec++} (rec % n) == (i % n)' "$FASTA" > "$SHARD"
echo "shard $I/$N: $(grep -c '^>' "$SHARD") contigs"

python "$TNCOMP_FINDER" -f "$SHARD" -o "$OUTDIR" -p "${SLURM_CPUS_PER_TASK:-2}" -i 90 -c 95 -g
