#!/bin/bash
#SBATCH -J audit_step2_ncbi_fetch
#SBATCH -n 1
#SBATCH --cpus-per-task=5
#SBATCH --mem=16G
#SBATCH -o /nfs/users/sgol/mgr/logs/audit_step2_%j.out
#SBATCH -e /nfs/users/sgol/mgr/logs/audit_step2_%j.err

# Uwaga: 24k assembly × ~1 req = ~3000s przy 8 req/s. Z marginesem dajemy 8h.
# Skrypt jest RESUMABLE — można ubić i wznowić bez utraty postępu.

set -euo pipefail

export NCBI_API_KEY="REDACTED_SET_VIA_DOTENV"
export EDIRECT_EMAIL="redacted@example.org"

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate mgr

cd /nfs/users/sgol/mgr

python jobs/audit_step2_fetch_ncbi.py \
    --inventory-gb   audit/local_gb_inventory.parquet \
    --inventory-coex audit/local_gb_coex_inventory.parquet \
    --outdir         audit/ncbi_sequence_reports \
    --api-key        "${NCBI_API_KEY}" \
    --email          "${EDIRECT_EMAIL}" \
    --workers        5

# Jeśli chcesz ponowić błędy, odkomentuj:
# python jobs/audit_step2_fetch_ncbi.py ... --retry-errors

echo "DONE: Step 2"
