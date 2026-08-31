#!/usr/bin/env python3
from pathlib import Path
from Bio import SeqIO

GB_ROOT = Path("/nfs/users/sgol/mgr/data/nuccore/gb")
FAA = Path("/nfs/users/sgol/mgr/data/assemblies/parsed/nuccore_proteins.faa")

# --- 1. Odczyt protein_id z FASTA ---
faa_ids = set()
with FAA.open() as f:
    for line in f:
        if line.startswith(">"):
            faa_ids.add(line.split("|")[0][1:])

print("[INFO] Protein IDs w FASTA:", len(faa_ids))

# --- 2. Odczyt protein_id z .gb ---
gb_ids = set()
gb_ids_with_translation = set()
gb_ids_without_translation = set()

gb_files = list(GB_ROOT.rglob("*.gb"))
print("[INFO] GenBank files:", len(gb_files))

for i, gb in enumerate(gb_files, 1):
    try:
        record = SeqIO.read(gb, "genbank")
    except:
        continue

    for feat in record.features:
        if feat.type != "CDS":
            continue
        pid = feat.qualifiers.get("protein_id", [""])[0]

        if pid == "":
            continue

        if "translation" in feat.qualifiers:
            gb_ids_with_translation.add(pid)
        else:
            gb_ids_without_translation.add(pid)

        gb_ids.add(pid)

    if i % 500 == 0:
        print(f"[PROG] {i}/{len(gb_files)}…")

print("\n[SUMMARY]")
print("Protein IDs w GB (wszystkie):        ", len(gb_ids))
print("Protein IDs w GB (z translation):    ", len(gb_ids_with_translation))
print("Protein IDs w GB (bez translation):  ", len(gb_ids_without_translation))

# 3. Comparison
missing_in_faa = gb_ids_with_translation - faa_ids
extra_in_faa   = faa_ids - gb_ids

print("\n[RESULTS]")
print("CDS with a translation missing from the FASTA:", len(missing_in_faa))
print("Protein ids in the FASTA absent from the .gb:", len(extra_in_faa))

# a sample
print("\nExamples of the missing (up to 20):")
for x in list(missing_in_faa)[:20]:
    print("  ", x)
