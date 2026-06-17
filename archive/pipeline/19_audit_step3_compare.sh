#!/bin/bash
#SBATCH -J audit_step3_compare
#SBATCH -n 1
#SBATCH --cpus-per-task=4
#SBATCH --mem=120G
#SBATCH -o /nfs/users/sgol/mgr/logs/audit_step3_%j.out
#SBATCH -e /nfs/users/sgol/mgr/logs/audit_step3_%j.err

# Miliony contigów w pamięci → potrzeba trochę RAM

set -euo pipefail

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate mgr

cd /nfs/users/sgol/mgr

python jobs/audit_step3_compare.py \
    --inventory-gb      audit/local_gb_inventory.parquet \
    --inventory-coex    audit/local_gb_coex_inventory.parquet \
    --no-asm-inventory  audit/no_asm_inventory.parquet \
    --ncbi-reports-dir  audit/ncbi_sequence_reports \
    --outdir            audit/reports

echo "DONE: Step 3"
