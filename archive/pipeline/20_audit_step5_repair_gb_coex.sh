#!/bin/bash
#SBATCH --job-name=audit_step5
#SBATCH --output=logs/audit_step5_%j.out
#SBATCH --error=logs/audit_step5_%j.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G

set -euo pipefail

mkdir -p logs

export NCBI_API_KEY="REDACTED_SET_VIA_DOTENV"
export EDIRECT_EMAIL="redacted@example.org"

echo "Python: $(which python)"
echo "Env: ${CONDA_DEFAULT_ENV:-unknown}"

python jobs/audit_step5_repair.py \
  --actions    audit/repair_gb_coex/repair_actions.parquet \
  --to-fetch   audit/repair_gb_coex/missing_to_fetch.parquet \
  --coex-root  data/nuccore/gb_coex \
  --workers    8 \
  --batch-size 50 \
  --rate       8.0 \
  --phase      B

echo "DONE: Step 5 (B)"
