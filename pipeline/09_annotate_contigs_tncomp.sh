#!/bin/bash
#SBATCH -J tncomp
#SBATCH --array=1-12
#SBATCH -n 2
#SBATCH --mem=8G
#SBATCH -p U22
#SBATCH -w hpc3
#SBATCH -o /nfs/users/sgol/mgr/logs/tncomp.log
#SBATCH -e /nfs/users/sgol/mgr/logs/tncomp.log

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate tncomp

ROOT=/nfs/users/sgol/mgr
SPLIT_DIR=$ROOT/data/assemblies_3101/split_tncomp
OUT_BASE=$ROOT/data/results/tncomp

INPUT=$(ls $SPLIT_DIR/nuccore_contigs.*.fna | sort -V | sed -n "${SLURM_ARRAY_TASK_ID}p")
OUTDIR=$OUT_BASE/$(basename "$INPUT" .fna)

mkdir -p "$OUTDIR"

echo "===== [$(date)] START task $SLURM_ARRAY_TASK_ID on $(hostname) ====="
echo "Input:  $INPUT"
echo "Output: $OUTDIR"

python /nfs/users/sgol/miniconda3/envs/tncomp/bin/TnComp_finder/TnComp_finder.py \
  -f "$INPUT" \
  -o "$OUTDIR" \
  -p 2 \
  -i 90 \
  -c 95 \
  -g

echo "===== [$(date)] END task $SLURM_ARRAY_TASK_ID ====="
