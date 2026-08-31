#!/bin/bash
#SBATCH -J methmm
#SBATCH -n 24
#SBATCH --mem=120G
#SBATCH -o logs/methmm_%j.out
#SBATCH -e logs/methmm_%j.err
#SBATCH -w hpc1
#
# Metal resistance genes by profile search against MetHMM.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

hmmsearch --cpu 24 -E 1e-5 --tblout $MGR_ROOT/data/results/methmm/methmm_all_vs_all.tbl \
  $METHMM_DB \
  $MGR_ROOT/data/assemblies_3101/parsed/nuccore_proteins.faa \
  > $MGR_ROOT/data/results/methmm/methmm_all_vs_all.out
