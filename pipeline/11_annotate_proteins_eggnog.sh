#!/bin/bash
#SBATCH -J annotate_proteins_eggnog
#SBATCH -n 8
#SBATCH --mem=64G
#SBATCH -o /nfs/users/sgol/mgr/logs/annotate_proteins_eggnog_%j.out
#SBATCH -e /nfs/users/sgol/mgr/logs/annotate_proteins_eggnog_%j.err
#SBATCH -w hpc2

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate eggnog

INFILE=/nfs/users/sgol/mgr/data/assemblies_3101/parsed/nuccore_proteins.faa
OUTDIR=/nfs/users/sgol/mgr/data/results/eggnog
DBDIR=/nfs/storage/dbs/eggnogg_mapper_db
TMPDIR=/nfs/users/sgol/mgr/tmp/eggnog

mkdir -p "$OUTDIR" "$TMPDIR"

# --- etap główny: wyszukiwanie homologów + adnotacja funkcji ---
emapper.py \
  -i "$INFILE" \
  --itype proteins \
  -m diamond \
  --cpu 8 \
  --dbmem \
  --data_dir "$DBDIR" \
  --output nuccore_proteins \
  --output_dir "$OUTDIR" \
  --temp_dir "$TMPDIR" \
  --no_file_comments \
  --override
