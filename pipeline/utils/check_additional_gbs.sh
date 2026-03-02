#!/bin/bash
#SBATCH -J diag_gb_coverage
#SBATCH -n 20
#SBATCH --mem=120G
#SBATCH -w hpc1
#SBATCH -o /nfs/users/sgol/mgr/logs/diag_gb_coverage_%j.out
#SBATCH -e /nfs/users/sgol/mgr/logs/diag_gb_coverage_%j.err

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate mgr

echo "[INFO] Start diagnostyki GenBank → FASTA"
echo "[INFO] Host: $(hostname)"
echo "[INFO] Time: $(date)"

python3 << 'PY'
from pathlib import Path
from Bio import SeqIO

ROOT = Path("/nfs/users/sgol/mgr")
GB_ROOT = ROOT / "data/nuccore/gb"
FA = ROOT / "data/assemblies/parsed/nuccore_contigs.fna"

print("\n[1] Wczytywanie ID z FASTA…")

parsed_ids = {rec.id for rec in SeqIO.parse(FA, "fasta")}
print("   • Contigi w parsed FASTA:", len(parsed_ids))

print("\n[2] Szukanie WSZYSTKICH plików *.gb …")
gb_files = sorted(GB_ROOT.rglob("*.gb"))
print("   • Znaleziono plików .gb:", len(gb_files))

gb_ids = set()
empty = []

print("\n[3] Ekstrakcja rekordów z każdego .gb…")

for gb in gb_files:
    try:
        rec = next(SeqIO.parse(gb, "genbank"))
        gb_ids.add(rec.id)
    except Exception as e:
        empty.append(str(gb))

print("   • Rekordy GenBank:", len(gb_ids))
print("   • Puste/uszkodzone pliki:", len(empty))

if empty:
    print("   • Przykłady pustych:", empty[:10])

print("\n[4] Porównanie FASTA ↔ GenBank…")

missing = parsed_ids - gb_ids
extra   = gb_ids - parsed_ids

print("   • ID w FASTA bez pliku .gb:", len(missing))
print("   • ID w .gb ale nie w FASTA:", len(extra))

print("\n[5] Przykłady brakujących (do 20):")
print(sorted(list(missing))[:20])

print("\n[6] Przykłady dodatkowych (do 20):")
print(sorted(list(extra))[:20])

print("\n[INFO] Koniec diagnostyki.")
PY
