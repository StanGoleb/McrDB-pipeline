#!/bin/bash
#SBATCH -n 16
#SBATCH --mem=64GB
#SBATCH -J fetch_nuccore
#SBATCH -w hpc2
#SBATCH -o /nfs/users/sgol/mgr/logs/fetch_nuccore_%j.out
#SBATCH -e /nfs/users/sgol/mgr/logs/fetch_nuccore_%j.err

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate mgr

python3 jobs/fetch_nuccore_3101_coex.py
