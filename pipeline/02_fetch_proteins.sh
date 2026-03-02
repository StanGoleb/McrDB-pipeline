#!/bin/bash
#SBATCH -n 8
#SBATCH --mem=16GB
#SBATCH -J fetch_proteins
#SBATCH -w hpc2
#SBATCH -o /nfs/users/sgol/mgr/logs/fetch_proteins_%j.out
#SBATCH -e /nfs/users/sgol/mgr/logs/fetch_proteins_%j.err

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate mgr

python3 jobs/fetch_proteins_from_mmseqs.py
