#!/bin/bash
#SBATCH -J audit_step1_inventory
#SBATCH -n 1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH -o /nfs/users/sgol/mgr/logs/audit_step1_%j.out
#SBATCH -e /nfs/users/sgol/mgr/logs/audit_step1_%j.err
#SBATCH --time=04:00:00

set -euo pipefail

eval "$(conda shell.bash hook)"
conda activate mgr

echo "Python: $(which python)"
echo "Env: ${CONDA_DEFAULT_ENV}"

mkdir -p /nfs/users/sgol/mgr/audit

cd /nfs/users/sgol/mgr

python jobs/audit_step1_local_inventory.py \
    --gb-dir    data/nuccore/gb \
    --coex-dir  data/nuccore/gb_coex \
    --outdir    audit \
    --workers   16

echo "DONE: Step 1"
