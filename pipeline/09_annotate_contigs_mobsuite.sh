#!/bin/bash
#SBATCH -J annotate_contigs_mobsuite
#SBATCH -n 24
#SBATCH --mem=120G
#SBATCH -o /nfs/users/sgol/mgr/logs/annotate_contigs_mobsuite_%j.out
#SBATCH -e /nfs/users/sgol/mgr/logs/annotate_contigs_mobsuite_%j.err
#SBATCH -w hpc3

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate mob

OUTDIR=/nfs/users/sgol/mgr/data/results/mobsuite
mkdir -p $OUTDIR

mob_recon \
  -i /nfs/users/sgol/mgr/data/assemblies_3101/parsed/nuccore_contigs.fna \
  -o $OUTDIR \
  -n 24 \
  -d /nfs/storage/dbs/mobsuite_2023_02_22 \
  --force
