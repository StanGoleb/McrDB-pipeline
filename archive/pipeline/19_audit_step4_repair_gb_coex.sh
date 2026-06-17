#!/bin/bash
#SBATCH --job-name=audit_step4
#SBATCH --output=logs/audit_step4_%j.out
#SBATCH --error=logs/audit_step4_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G

set -euo pipefail

mkdir -p logs audit/repair_gb_coex

echo "Python: $(which python)"
echo "Env: ${CONDA_DEFAULT_ENV:-unknown}"

python jobs/audit_step4_repair_gb_coex.py \
  --inventory-gb audit/local_gb_inventory.parquet \
  --inventory-coex audit/local_gb_coex_inventory.parquet \
  --ncbi-reports-dir audit/ncbi_sequence_reports \
  --gb-root data/nuccore/gb \
  --coex-root data/nuccore/gb_coex \
  --outdir audit/repair_gb_coex \
  --dry-run \
  --delete-wgs-masters

echo "DONE: Step 4"
