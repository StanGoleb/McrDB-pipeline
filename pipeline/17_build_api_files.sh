#!/bin/bash
#SBATCH -J api_files
#SBATCH -n 4
#SBATCH --mem=16G
#SBATCH -o /nfs/users/sgol/mgr/logs/api_files_%j.out
#SBATCH -e /nfs/users/sgol/mgr/logs/api_files_%j.err

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate mgr

python jobs/build_api_files.py \
  --proteins data/results/extracted_metadata/proteins.parquet \
  --outdir data/results/extracted_metadata/api
