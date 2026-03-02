#!/bin/bash
#SBATCH -J annotate_ipg_dbsource
#SBATCH -n 12
#SBATCH --mem=64G
#SBATCH -o logs/annotate_ipg_dbsource_%j.out
#SBATCH -e logs/annotate_ipg_dbsource_%j.err
#SBATCH -w hpc1

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate mgr

python3 jobs/annotate_ipg_dbsource.py
