#!/usr/bin/env python3
import os
import pandas as pd
from Bio import SeqIO
from Bio.Seq import UndefinedSequenceError
from pathlib import Path
from datetime import datetime
import re

ROOT = Path(os.environ["MGR_ROOT"])
GB_DIR = ROOT / "data/nuccore/gb_coex"
OUT_DIR = ROOT / "data/assemblies/parsed_coex"
OUT_DIR.mkdir(parents=True, exist_ok=True)
LOG = ROOT / "logs/parse_nuccore_coex.log"

def log(msg):
    ts = datetime.now().strftime("[%Y-%m-%d %H:%M:%S]")
    line = f"{ts} {msg}"
    print(line, flush=True)
    with open(LOG, "a") as f: f.write(line + "\n")

records_meta = []
records_cds = []
fna_out = OUT_DIR / "nuccore_contigs.fna"
fna = open(fna_out, "w")

log(f"[INIT] Parsing GenBank files from {GB_DIR}")
gb_files = sorted(GB_DIR.rglob("*.gb")) + sorted(GB_DIR.rglob("*.gb.gz"))
log(f"[INFO] {len(gb_files):,} files found")

skipped_seq_count = 0

for i, gb_path in enumerate(gb_files, 1):
    try:
        if gb_path.suffix == ".gz":
            import gzip as _gz
            with _gz.open(gb_path, "rt") as _fh:
                gb_record = SeqIO.read(_fh, "genbank")
        else:
            gb_record = SeqIO.read(gb_path, "genbank")
    except Exception as e:
        log(f"[WARN] {gb_path.name}: could not parse: {e}")
        continue

    acc = gb_record.id
    desc = gb_record.description
    org = gb_record.annotations.get("organism", "")

    # The sequence may be absent from the record.
    try:
        seq = str(gb_record.seq)
    except UndefinedSequenceError:
        log(f"[WARN] {gb_path.name} - sekwencja niezdefiniowana, pomijam zapis FASTA")
        seq = ""
        skipped_seq_count += 1
    except Exception as e:
        log(f"[WARN] {gb_path.name}: could not read the sequence: {e}")
        seq = ""
        skipped_seq_count += 1

    length = len(seq)
    features = gb_record.features

    # Write FASTA only when there is a sequence.
    if seq:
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
        # Coordinates live on the Location object, so they parse even with no sequence.
        try:
            start, end, strand = int(loc.start), int(loc.end), loc.strand
        except Exception as e:
            log(f"[WARN] {gb_path.name}: unusable CDS location: {e}")
            continue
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

    if i % 1000 == 0:
        log(f"[PROG] {i}/{len(gb_files)} files parsed")

fna.close()
log("[INFO] Zapisano sekwencje FASTA")
if skipped_seq_count:
    log(f"[WARN] skipped {skipped_seq_count} records with no sequence")

df_meta = pd.DataFrame(records_meta)
df_cds = pd.DataFrame(records_cds)

df_meta.to_parquet(OUT_DIR / "nuccore_meta.parquet", index=False)
df_cds.to_parquet(OUT_DIR / "cds_features.parquet", index=False)
df_meta.to_csv(OUT_DIR / "nuccore_meta.csv", index=False)
df_cds.to_csv(OUT_DIR / "cds_features.csv", index=False)

log(f"[DONE] wrote {len(df_meta):,} metadata and {len(df_cds):,} CDS records")
