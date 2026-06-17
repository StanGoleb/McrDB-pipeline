#!/usr/bin/env python3
import pandas as pd
from Bio import SeqIO
from pathlib import Path
from datetime import datetime
import re

ROOT = Path("/nfs/users/sgol/mgr")
GB_DIR = ROOT / "data/nuccore/gb_3101"
OUT_DIR = ROOT / "data/assemblies_3101/parsed"
OUT_DIR.mkdir(parents=True, exist_ok=True)
LOG = ROOT / "logs/parse_nuccore.log"

def log(msg):
    ts = datetime.now().strftime("[%Y-%m-%d %H:%M:%S]")
    line = f"{ts} {msg}"
    print(line, flush=True)
    with open(LOG, "a") as f: f.write(line + "\n")

records_meta = []
records_cds = []
fna_out = OUT_DIR / "nuccore_contigs.fna"
fna = open(fna_out, "w")

log(f"[INIT] Parsowanie plików GenBank z {GB_DIR}")
gb_files = list(GB_DIR.rglob("*.gb"))
log(f"[INFO] Znaleziono {len(gb_files):,} plików")

for i, gb_path in enumerate(gb_files, 1):
    try:
        gb_record = SeqIO.read(gb_path, "genbank")
    except Exception as e:
        log(f"[WARN] {gb_path.name} - nie udało się sparsować: {e}")
        continue

    acc = gb_record.id
    desc = gb_record.description
    seq = str(gb_record.seq)
    org = gb_record.annotations.get("organism", "")
    length = len(seq)
    features = gb_record.features

    # zapis sekwencji FASTA
    fna.write(f">{acc} {org}\n{seq}\n")

    records_meta.append({
        "nucleotide": acc,
        "description": desc,
        "organism": org,
        "length": length,
        "source_file": str(gb_path),
    })

    # CDS features
    for f in features:
        if f.type != "CDS":
            continue
        loc = f.location
        start, end, strand = int(loc.start), int(loc.end), loc.strand
        product = f.qualifiers.get("product", [""])[0]
        gene = f.qualifiers.get("gene", [""])[0]
        protein_id = f.qualifiers.get("protein_id", [""])[0]
        records_cds.append({
            "nucleotide": acc,
            "start": start,
            "end": end,
            "strand": strand,
            "gene": gene,
            "product": product,
            "protein_id": protein_id
        })

    if i % 100 == 0:
        log(f"[PROG] {i}/{len(gb_files)} plików sparsowano")

fna.close()
log("[INFO] Zapisano sekwencje FASTA")

df_meta = pd.DataFrame(records_meta)
df_cds = pd.DataFrame(records_cds)

df_meta.to_parquet(OUT_DIR / "nuccore_meta.parquet", index=False)
df_cds.to_parquet(OUT_DIR / "cds_features.parquet", index=False)
df_meta.to_csv(OUT_DIR / "nuccore_meta.csv", index=False)
df_cds.to_csv(OUT_DIR / "cds_features.csv", index=False)

log(f"[DONE] Zapisano meta ({len(df_meta):,}) i CDS ({len(df_cds):,}) rekordów")
