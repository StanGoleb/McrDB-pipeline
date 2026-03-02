#!/usr/bin/env python3
import pandas as pd
import numpy as np
from pathlib import Path
from datetime import datetime

ROOT = Path("/nfs/users/sgol/mgr")
INPUT = ROOT / "data/ipg/raw/ipg_full.parquet"
OUTDIR = ROOT / "data/ipg/dedup"
OUTDIR.mkdir(parents=True, exist_ok=True)
LOGFILE = ROOT / "logs/dedup_ipg.log"

def log(msg):
    ts = datetime.now().strftime("[%Y-%m-%d %H:%M:%S]")
    line = f"{ts} {msg}"
    print(line, flush=True)
    with open(LOGFILE, "a") as f:
        f.write(line + "\n")

log(f"[INIT] Wczytywanie pliku: {INPUT}")
df = pd.read_parquet(INPUT)
log(f"[INFO] Załadowano {len(df):,} rekordów IPG")

# oznacz źródło nukleotydu (RefSeq vs INSDC)
df["nuc_source"] = np.where(df["nucleotide"].str.contains("_", na=False), "RefSeq", "INSDC")
# rdzeń numeru nukleotydu (po podkreśleniu)
df["nuc_core"] = df["nucleotide"].str.split("_").str[-1]
# podział assembly na źródło (GCA/GCF) i numer
df[["asm_source", "asm_core"]] = df["assembly"].str.split("_", n=1, expand=True)

log("[STEP] Sortowanie wg preferencji źródła (RefSeq > INSDC)")
df_sorted = df.sort_values("nuc_source", ascending=False)

log("[STEP] Usuwanie duplikatów wg (asm_core, organism, strain, start, stop, strand)")
df_dedup = df_sorted.drop_duplicates(
    subset=["asm_core", "organism", "strain", "start", "stop", "strand"],
    keep="first"
).reset_index(drop=True)

log(f"[DONE] Deduplikacja zakończona: {len(df)} → {len(df_dedup)} rekordów")

out_pq = OUTDIR / "ipg_dedup.parquet"
out_csv = OUTDIR / "ipg_dedup.csv"

df_dedup.to_parquet(out_pq, index=False)
df_dedup.to_csv(out_csv, index=False)
log(f"[SAVED] Zapisano: {out_csv} oraz {out_pq}")
