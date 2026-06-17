#!/bin/bash
#SBATCH -n 24
#SBATCH --mem=120GB
#SBATCH -J parse_nuccore
#SBATCH -w hpc1
#SBATCH -o /nfs/users/sgol/mgr/logs/parse_nuccore_addit_%j.out
#SBATCH -e /nfs/users/sgol/mgr/logs/parse_nuccore_addit_%j.err

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate mgr

python3 jobs/parse_nuccore.py
