#!/bin/bash
#SBATCH -J all_vs_all_mcr
#SBATCH -n 20
#SBATCH --mem=120G
#SBATCH -o /nfs/users/sgol/mgr/logs/allvsall_%j.out
#SBATCH -e /nfs/users/sgol/mgr/logs/allvsall_%j.err
#SBATCH -w hpc2

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate mgr

FASTA=data/results/AllVsAll/filtered_proteins.fasta
DB=data/results/AllVsAll/mcr_db
RAW_OUT=data/results/AllVsAll/all_vs_all_blast.txt
FINAL_OUT=data/results/AllVsAll/all_vs_all_blast_filtered.txt

echo "Tworzę bazę BLAST..."
makeblastdb -in $FASTA -dbtype prot -out $DB

echo "Uruchamiam BLASTp all-vs-all..."
blastp -query $FASTA -db $DB \
  -out $RAW_OUT \
  -num_threads 12 \
  -outfmt 6 \
  -qcov_hsp_perc 75

echo "Filtruję wyniki po identyczności >=60%..."
awk '$3 >= 60' $RAW_OUT > $FINAL_OUT

echo "Zakończono! Wyniki w $FINAL_OUT"
