#!/bin/bash
#SBATCH -n 4
#SBATCH --mem=8GB
#SBATCH -J dedup_ipg
#SBATCH -w hpc2
#SBATCH -o /nfs/users/sgol/mgr/logs/dedup_ipg_%j.out
#SBATCH -e /nfs/users/sgol/mgr/logs/dedup_ipg_%j.err

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate mgr

python3 jobs/dedup_ipg.py
