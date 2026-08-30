#!/bin/bash
#SBATCH -J group_nbh
#SBATCH -w hpc2
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH -o logs/group_nbh_%j.out
#SBATCH -e logs/group_nbh_%j.err

# Groups mcr neighbourhoods into similarity groups from the sequence-orthologue
# clusters produced by 23_flankseq_cluster.sh, and picks per-variant
# representatives for the per-group clinker figures (24_clinker_groups.sh).
source config.sh && source "$CONDA_SH"
conda activate mgr
set -e
python3 jobs/group_neighborhoods.py
