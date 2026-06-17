#!/bin/bash
#SBATCH -J extract_proteins_from_gb
#SBATCH -n 8
#SBATCH --mem=64G
#SBATCH -o /nfs/users/sgol/mgr/logs/extract_proteins_from_gb_%j.out
#SBATCH -e /nfs/users/sgol/mgr/logs/extract_proteins_from_gb_%j.err
#SBATCH -w hpc2

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate mgr

OUTDIR=/nfs/users/sgol/mgr/data/assemblies_3101/parsed
GBCONTAIN=/nfs/users/sgol/mgr/data/nuccore/gb_3101
OUTFILE=$OUTDIR/nuccore_proteins.faa

mkdir -p "$OUTDIR"

echo "[$(date)] Extracting protein sequences from GenBank files in $GBCONTAIN..."
python <<'PYCODE'
from pathlib import Path
from Bio import SeqIO

gb_root = Path("/nfs/users/sgol/mgr/data/nuccore/gb_3101")
out_path = Path("/nfs/users/sgol/mgr/data/assemblies_3101/parsed/nuccore_proteins.faa")

count = 0
with out_path.open("w") as out_f:
    for gb_file in gb_root.rglob("*.gb"):
        for record in SeqIO.parse(gb_file, "genbank"):
            contig_id = record.id
            for feat in record.features:
                if feat.type == "CDS" and "translation" in feat.qualifiers:
                    prot_seq = feat.qualifiers["translation"][0]
                    prot_id = feat.qualifiers.get("protein_id", ["unknown"])[0]
                    product = feat.qualifiers.get("product", ["unknown"])[0]
                    start = int(feat.location.start)
                    end   = int(feat.location.end)
                    out_f.write(f">{prot_id}|{contig_id}|{start}_{end}\n{prot_seq}\n")
                    count += 1
print(f"[OK] Extracted {count} proteins to {out_path}")
PYCODE

echo "[$(date)] Extraction finished."
