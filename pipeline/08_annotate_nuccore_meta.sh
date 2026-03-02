#!/bin/bash
#SBATCH -n 16
#SBATCH --mem=64G
#SBATCH -J annotate_nuccore_meta
#SBATCH -o /nfs/users/sgol/mgr/logs/annotate_nuccore_meta_%j.out
#SBATCH -e /nfs/users/sgol/mgr/logs/annotate_nuccore_meta_%j.err
#SBATCH -w hpc3

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate mgr

python3 jobs/annotate_nuccore_meta.py
