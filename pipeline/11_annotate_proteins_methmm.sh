#!/bin/bash
#SBATCH -J methmm
#SBATCH -n 24
#SBATCH --mem=120G
#SBATCH -o logs/methmm_%j.out
#SBATCH -e logs/methmm_%j.err
#SBATCH -w hpc1

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate mgr

hmmsearch --cpu 24 -E 1e-5 --tblout /nfs/users/sgol/mgr/data/results/methmm/methmm_all_vs_all.tbl \
  /nfs/users/sgol/methmm_db/methmmdb_v1.0.hmm \
  /nfs/users/sgol/mgr/data/assemblies_3101/parsed/nuccore_proteins.faa \
  > /nfs/users/sgol/mgr/data/results/methmm/methmm_all_vs_all.out
