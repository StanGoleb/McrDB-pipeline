#!/bin/bash
#SBATCH -J ipg_db
#SBATCH -n 12
#SBATCH --mem=64G
#SBATCH -o /nfs/users/sgol/mgr/logs/ipg_db_%j.out
#SBATCH -e /nfs/users/sgol/mgr/logs/ipg_db_%j.err

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate mgr

python jobs/build_protein_database.py \
  --ipg data/ipg/dedup/ipg_dedup_v5.parquet \
  --gbdir data/nuccore/gb_3101 \
  --out data/results/extracted_metadata/proteins.parquet
