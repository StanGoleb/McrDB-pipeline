#!/usr/bin/env python3
import pandas as pd
import numpy as np
from pathlib import Path

ROOT = Path("/nfs/users/sgol/mgr")
INP  = ROOT/"data/ipg/raw/ipg_full.parquet"
OUT  = ROOT/"data/ipg/dedup/ipg_dedup_v2.parquet"

df = pd.read_parquet(INP)

# source
df["nuc_source"] = np.where(
    df["nucleotide"].astype(str).str.contains("_", na=False),
    "RefSeq", "INSDC"
)

# asm_core
df[["asm_source","asm_core"]] = (
    df["assembly"]
    .astype(str)
    .str.split("_", n=1, expand=True)
)

# sort: prefer RefSeq
df = df.sort_values("nuc_source", ascending=False)

# --- split ---
with_asm = df[df["asm_core"].notna()].copy()
no_asm   = df[df["asm_core"].isna()].copy()

# dedup ONLY where asm_core exists
with_asm = with_asm.drop_duplicates(
    subset=["asm_core","organism","strain","start","stop","strand"],
    keep="first"
)

df_v2 = pd.concat([with_asm, no_asm], ignore_index=True)

df_v2.to_parquet(OUT, index=False)

print("ipg_full:", len(df))
print("ipg_dedup_v2:", len(df_v2))
print("delta:", len(df_v2) - len(df[df.index.isin(df_v2.index)]))
