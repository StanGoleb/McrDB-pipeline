#!/usr/bin/env python3
import pandas as pd
from Bio import SeqIO
from pathlib import Path
from datetime import datetime

ROOT = Path("/nfs/users/sgol/mgr")
GB_DIR = ROOT / "data/nuccore/gb/NO_ASM"
OUT_DIR = ROOT / "data/assemblies/parsed_additional"
OUT_DIR.mkdir(parents=True, exist_ok=True)
LOG = ROOT / "logs/parse_nuccore_additional.log"

def log(msg):
    ts = datetime.now().strftime("[%Y-%m-%d %H:%M:%S]")
    line = f"{ts} {msg}"
    print(line, flush=True)
    with open(LOG, "a") as f: f.write(line + "\n")

records_meta = []
records_cds = []
fna_out = OUT_DIR / "nuccore_contigs_additional.fna"
fna = open(fna_out, "w")

log(f"[INIT] Parsowanie dodatkowych plików z {GB_DIR}")
gb_files = list(GB_DIR.glob("*.gb"))
log(f"[INFO] Znaleziono {len(gb_files):,} plików")

for i, gb_path in enumerate(gb_files, 1):
    try:
        gb_record = SeqIO.read(gb_path, "genbank")
    except Exception as e:
        log(f"[WARN] {gb_path.name} - błąd: {e}")
        continue

    acc = gb_record.id
    org = gb_record.annotations.get("organism", "")
    seq = str(gb_record.seq)
    length = len(seq)
    desc = gb_record.description

    fna.write(f">{acc} {org}\n{seq}\n")

    records_meta.append({
        "nucleotide": acc,
        "description": desc,
        "organism": org,
        "length": length,
        "source_file": str(gb_path)
    })

    for f in gb_record.features:
        if f.type == "CDS":
            loc = f.location
            records_cds.append({
                "nucleotide": acc,
                "start": int(loc.start),
                "end": int(loc.end),
                "strand": loc.strand,
                "gene": f.qualifiers.get("gene", [""])[0],
                "product": f.qualifiers.get("product", [""])[0],
                "protein_id": f.qualifiers.get("protein_id", [""])[0],
            })

fna.close()

df_meta = pd.DataFrame(records_meta)
df_cds  = pd.DataFrame(records_cds)

df_meta.to_parquet(OUT_DIR/"nuccore_meta_additional.parquet", index=False)
df_cds.to_parquet(OUT_DIR/"cds_features_additional.parquet", index=False)

log(f"[DONE] zapisano meta={len(df_meta)}  cds={len(df_cds)}")
