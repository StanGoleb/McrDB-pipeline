#!/bin/bash
#SBATCH -J all_vs_116_mcr
#SBATCH -n 20
#SBATCH --mem=120G
#SBATCH -o /nfs/users/sgol/mgr/logs/allvs116_%j.out
#SBATCH -e /nfs/users/sgol/mgr/logs/allvs116_%j.err
#SBATCH -w hpc2

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate mgr

FASTA_ALL=data/results/AllVs116/filtered_proteins.fasta
FASTA_116=data/results/AllVs116/ref116_proteins.fasta
DB=data/results/AllVs116/mcr_db
RAW_OUT=data/results/AllVs116/all_vs_all_blast.txt
FINAL_OUT=data/results/AllVs116/all_vs_all_blast_filtered.txt

echo "Tworzę bazę BLAST..."
makeblastdb -in $FASTA_116 -dbtype prot -out $DB

echo "Uruchamiam BLASTp all-vs-all..."
blastp -query $FASTA_ALL -db $DB \
  -out $RAW_OUT \
  -num_threads 20 \
  -outfmt 6 \
  -evalue 1e-3
  -word_size 2 \
  -matrix BLOSUM45

echo "Filtruję wyniki po identyczności >=60%..."
awk '$3 >= 60' $RAW_OUT > $FINAL_OUT

echo "Zakończono! Wyniki w $FINAL_OUT"
