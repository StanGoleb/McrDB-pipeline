#!/bin/bash
#SBATCH -J proteins_sqlite
#SBATCH -n 4
#SBATCH --mem=32G
#SBATCH -o /nfs/users/sgol/mgr/logs/proteins_sqlite_%j.out
#SBATCH -e /nfs/users/sgol/mgr/logs/proteins_sqlite_%j.err

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate mgr

python jobs/build_sqlite_db.py \
  --parquet data/results/extracted_metadata/proteins.parquet \
  --out data/results/extracted_metadata/proteins.sqlite
