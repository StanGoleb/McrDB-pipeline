#!/usr/bin/env python3
import os
import pandas as pd, re
from Bio import SeqIO
from pathlib import Path
from datetime import datetime

ROOT = Path(os.environ["MCRDB_ROOT"])
NUCCORE_META = ROOT / "data/assemblies_3101/parsed/nuccore_meta.parquet"
IPG_DEDUP = ROOT / "data/ipg/dedup/ipg_dedup_v5.parquet"
GB_DIR = ROOT / "data/nuccore/gb_3101"
OUT_DIR = ROOT / "data/nuccore/meta"
OUT_DIR.mkdir(parents=True, exist_ok=True)
LOG = ROOT / "logs/annotate_nuccore_meta.log"

def log(msg):
    ts = datetime.now().strftime("[%Y-%m-%d %H:%M:%S]")
    line = f"{ts} {msg}"
    print(line, flush=True)
    with open(LOG, "a") as f: f.write(line + "\n")

log(f"[INIT] Annotating nuccore: TPA flag, taxonomy, length")
log(f"[INFO] Odczyt meta: {NUCCORE_META}")
meta = pd.read_parquet(NUCCORE_META)
log(f"[INFO] {len(meta):,} metadata records")

log(f"[INFO] Odczyt IPG: {IPG_DEDUP}")
ipg = pd.read_parquet(IPG_DEDUP)
ipg = ipg[["nucleotide","organism","taxid","strain"]].drop_duplicates("nucleotide")
log(f"[INFO] {len(ipg):,} distinct nucleotides in the IPG set")

# TPA flag, read from the GenBank records
pat_tpa = re.compile(r'(?:\bTPA\b|TPA:|Third\s+Party\s+Annotation)', re.IGNORECASE)
rows = []
gb_files = list(GB_DIR.glob("**/*.gb"))
log(f"[INFO] Szukanie TPA w {len(gb_files):,} plikach GenBank")

for gb in gb_files:
    for rec in SeqIO.parse(str(gb), "genbank"):
        accs = (rec.annotations.get("accessions") or [rec.id])
        acc  = accs[0]
        ver  = rec.annotations.get("sequence_version")
        accv = rec.id if re.search(r"\.\d+$", rec.id) else (f"{acc}.{ver}" if ver else acc)

        definition = rec.description or ""
        comment = rec.annotations.get("comment", "") or ""
        keywords = ";".join(rec.annotations.get("keywords", []) or [])

        is_tpa = (
            bool(pat_tpa.search(definition)) or
            bool(pat_tpa.search(comment)) or
            bool(pat_tpa.search(keywords))
        )
        rows.append({"nucleotide": accv, "is_tpa": is_tpa})

df_tpa = pd.DataFrame(rows).drop_duplicates("nucleotide")
log(f"[INFO] TPA znaleziono w {df_tpa['is_tpa'].sum():,} sekwencjach")

# Merge the metadata sources
meta_full = (
    meta.merge(ipg, on="nucleotide", how="left")
        .merge(df_tpa, on="nucleotide", how="left")
)

meta_full["is_tpa"] = meta_full["is_tpa"].fillna(False)
meta_full["length"] = meta_full["length"].astype(int)

log(f"[INFO] {len(meta_full):,} records after the merge")
tpa_count = meta_full["is_tpa"].sum()
log(f"[INFO] Oznaczono {tpa_count:,} sekwencji jako TPA ({tpa_count/len(meta_full):.2%})")

# Write both the full table and the TPA-free one
out_full = OUT_DIR / "nuccore_meta_annotated.parquet"
out_tpa_free = OUT_DIR / "nuccore_meta_TPA_free.parquet"

meta_full.to_parquet(out_full, index=False)
meta_full[~meta_full["is_tpa"]].to_parquet(out_tpa_free, index=False)

log(f"[SAVED] {out_full.name} (all) and {out_tpa_free.name} (TPA removed)")
log("[DONE] nuccore annotation complete")
