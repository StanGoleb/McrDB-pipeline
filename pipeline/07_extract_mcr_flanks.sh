#!/bin/bash
#SBATCH -n 20
#SBATCH --mem=120GB
#SBATCH -J extract_mcr_flanks
#SBATCH -w hpc2
#SBATCH -o /nfs/users/sgol/mgr/logs/extract_mcr_flanks_%j.out
#SBATCH -e /nfs/users/sgol/mgr/logs/extract_mcr_flanks_%j.err

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate mgr

python3 jobs/extract_mcr_flanks.py
