#!/bin/bash
#SBATCH -J extract_proteins_from_gb
#SBATCH -n 20
#SBATCH --mem=120G
#SBATCH -o logs/extract_proteins_from_gb_%j.out
#SBATCH -e logs/extract_proteins_from_gb_%j.err
#SBATCH -w hpc2
#
# Pull the CDS translations out of the fetched GenBank records.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

OUTDIR=$MGR_ROOT/data/assemblies/parsed_coex
GBCONTAIN=$MGR_ROOT/data/nuccore/gb_coex
OUTFILE=$OUTDIR/nuccore_proteins.faa

mkdir -p "$OUTDIR"

echo "[$(date)] Extracting protein sequences from GenBank files in $GBCONTAIN..."
python <<'PYCODE'
from pathlib import Path
from Bio import SeqIO

gb_root = Path("$MGR_ROOT/data/nuccore/gb_coex")
out_path = Path("$MGR_ROOT/data/assemblies/parsed_coex/nuccore_proteins.faa")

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
