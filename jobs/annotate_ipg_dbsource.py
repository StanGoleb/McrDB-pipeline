#!/usr/bin/env python3
import os
"""
Annotate IPG dedup rows with db_source ∈ {REF, IPG_REF, MMSEQS}.

Logic:
 - REF: exact match of the pair (protein, nucleotide) against 3101/final_pairs_116.tsv
 - IPG_REF: (approach A) otherwise, if ipg.row.query_accession equals any query_accession
            that appears in ipg rows matched as REF
 - MMSEQS: everything else

Outputs:
 - data/ipg/meta/ipg_dedup_v5_w_meta.csv  (all columns from dedup plus db_source)
 - data/ipg/meta/ipg_dedup_v5_meta_summary.txt (counts per source)
"""
import sys
from pathlib import Path
import pandas as pd

ROOT = Path(os.environ["MGR_ROOT"])
IPG_PARQ = ROOT / "data" / "ipg" / "dedup" / "ipg_dedup_v5.parquet"
REF_116 = ROOT / "3101" / "final_pairs_116.tsv"
OUT_DIR = ROOT / "data" / "ipg" / "meta"
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT_CSV = OUT_DIR / "ipg_dedup_v5_w_meta.csv"
OUT_SUM = OUT_DIR / "ipg_dedup_v5_meta_summary.txt"

def load_parquet(p: Path):
    if not p.exists():
        print(f"ERROR: missing file: {p}", file=sys.stderr)
        sys.exit(2)
    return pd.read_parquet(p)

def load_ref_116(p: Path):
    if not p.exists():
        print(f"ERROR: missing 116-ref file: {p}", file=sys.stderr)
        sys.exit(2)
    # file is TSV with columns (nucleotide, protein)
    return pd.read_csv(p, sep="\t", dtype=str, usecols=lambda c: c in ("nucleotide", "protein"))

def norm(s):
    if pd.isna(s):
        return ""
    s = str(s).strip()
    if (s.startswith('"') and s.endswith('"')) or (s.startswith("'") and s.endswith("'")):
        s = s[1:-1].strip()
    return s

def main():
    ipg = load_parquet(IPG_PARQ)
    print(f"[INFO] Loaded IPG dedup: {len(ipg):,} rows")

    # required columns
    for col in ("protein", "query_accession", "nucleotide"):
        if col not in ipg.columns:
            print(f"[FATAL] ipg_dedup_v5.parquet missing '{col}' column", file=sys.stderr)
            sys.exit(1)

    # read 116 refs (pairs)
    df116 = load_ref_116(REF_116)
    df116["protein_n"] = df116["protein"].fillna("").astype(str).map(norm)
    df116["nucleotide_n"] = df116["nucleotide"].fillna("").astype(str).map(norm)
    ref_pairs = set(zip(df116["protein_n"], df116["nucleotide_n"]))
    print(f"[INFO] Loaded {len(ref_pairs):,} unique REF (protein,nucleotide) pairs from {REF_116}")

    # prepare ipg normalized columns
    ipg = ipg.copy()
    ipg["protein"] = ipg["protein"].astype(str)
    ipg["query_accession"] = ipg["query_accession"].astype(str)
    ipg["nucleotide"] = ipg["nucleotide"].astype(str)

    ipg["protein_n"] = ipg["protein"].map(norm)
    ipg["nucleotide_n"] = ipg["nucleotide"].map(norm)
    ipg["query_accession_n"] = ipg["query_accession"].map(norm)

    # mark REF: exact (protein, nucleotide) pair match
    ipg["pair"] = list(zip(ipg["protein_n"], ipg["nucleotide_n"]))
    ipg["db_source"] = "MMSEQS"  # default
    is_ref = ipg["pair"].isin(ref_pairs)
    ipg.loc[is_ref, "db_source"] = "REF"
    print(f"[INFO] Marked {is_ref.sum():,} rows as REF (exact pair match)")

    # Approach A: group by query_accession observed in REF rows
    qaccs_from_ref = set(ipg.loc[is_ref, "query_accession_n"].dropna().unique())
    print(f"[INFO] Found {len(qaccs_from_ref):,} distinct query_accession(s) in dedup that map to REF pairs")

    is_ipg_ref = (~is_ref) & (ipg["query_accession_n"].isin(qaccs_from_ref))
    ipg.loc[is_ipg_ref, "db_source"] = "IPG_REF"
    print(f"[INFO] Marked {is_ipg_ref.sum():,} rows as IPG_REF (approach A: same query_accession)")

    # Save annotated CSV (drop helper cols)
    out = ipg.drop(columns=["protein_n", "nucleotide_n", "query_accession_n", "pair"])
    out.to_csv(OUT_CSV, index=False)
    print(f"[OK] Wrote annotated IPG CSV: {OUT_CSV}")

    # Summary counts
    counts = out["db_source"].value_counts().to_dict()
    with open(OUT_SUM, "w") as fh:
        fh.write("db_source\tcount\n")
        for k in ("REF", "IPG_REF", "MMSEQS"):
            fh.write(f"{k}\t{counts.get(k,0)}\n")
        fh.write(f"\nTOTAL\t{len(out):,}\n")
    print(f"[OK] Wrote summary: {OUT_SUM}")

    print("[SUMMARY]")
    for k in ("REF", "IPG_REF", "MMSEQS"):
        print(f"  {k}: {counts.get(k,0):,}")
    print(f"  total: {len(out):,}")

if __name__ == "__main__":
    main()
