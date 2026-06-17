#!/bin/bash
#SBATCH --job-name=audit_reverify
#SBATCH --output=logs/audit_reverify_%j.out
#SBATCH --error=logs/audit_reverify_%j.err
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=04:00:00

set -euo pipefail

mkdir -p logs audit/reports_post_repair

export NCBI_API_KEY="REDACTED_SET_VIA_DOTENV"
export EDIRECT_EMAIL="redacted@example.org"

echo "Python: $(which python)"
echo "Env: ${CONDA_DEFAULT_ENV:-unknown}"

# Step 1 — odbuduj inwentarz (nowe parquety nadpiszą stare)
echo "=== STEP 1: inwentarz ==="
python jobs/audit_step1_local_inventory.py \
  --gb-dir   data/nuccore/gb \
  --coex-dir data/nuccore/gb_coex \
  --outdir   audit \
  --workers  16

# Step 3 — pełny audit kompletności (NCBI JSON już mamy, nie trzeba Step 2)
echo "=== STEP 3: audit ==="
python jobs/audit_step3_compare.py \
  --inventory-gb     audit/local_gb_inventory.parquet \
  --inventory-coex   audit/local_gb_coex_inventory.parquet \
  --no-asm-inventory audit/no_asm_inventory.parquet \
  --ncbi-reports-dir audit/ncbi_sequence_reports \
  --outdir           audit/reports_post_repair

echo "DONE: reverify"
