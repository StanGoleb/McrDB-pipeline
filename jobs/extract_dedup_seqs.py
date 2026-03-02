#!/usr/bin/env python3
"""
Extract deduplicated protein sequences for All-vs-All.

- Reads protein accession list from data/ipg/dedup/ipg_dedup_v5.parquet (column 'protein')
- Produces:
    data/results/AllVsAll/filtered_proteins.ids      (one accession per line)
    data/results/AllVsAll/filtered_proteins.fasta    (FASTA with sequences matched from local file)
    data/results/AllVsAll/missing_filtered_proteins.ids (accessions not found in local FASTA)
- Matching strategy: match by first token of FASTA header (fast and aligns with common headers).
- Hardcoded paths (matches project layout).

Usage:
    python3 jobs/extract_dedup_seqs.py
"""
import sys
from pathlib import Path
import time

ROOT = Path("/nfs/users/sgol/mgr")
PARQ = ROOT / "data" / "ipg" / "dedup" / "ipg_dedup_v5.parquet"
PROTEIN_FA = ROOT / "data" / "assemblies_3101" / "parsed" / "nuccore_proteins.faa"
OUT_DIR = ROOT / "data" / "results" / "AllVsAll"
OUT_IDS = OUT_DIR / "filtered_proteins.ids"
OUT_FASTA = OUT_DIR / "filtered_proteins.fasta"
OUT_MISSING = OUT_DIR / "missing_filtered_proteins.ids"

def read_unique_proteins(parquet_path):
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] Reading protein accessions from {parquet_path}")
    prots = []
    try:
        import pyarrow.parquet as pq
        tbl = pq.read_table(parquet_path, columns=["protein"])
        prots = [None if v is None else str(v).strip() for v in tbl.column("protein").to_pylist()]
    except Exception:
        try:
            import pandas as pd
            df = pd.read_parquet(parquet_path, columns=["protein"])
            prots = df["protein"].astype(object).where(df["protein"].notna(), None).tolist()
        except Exception as e:
            print("ERROR: cannot read parquet file with pyarrow or pandas:", e, file=sys.stderr)
            sys.exit(1)
    clean = [p for p in prots if p and str(p).strip() != ""]
    unique = sorted(set(clean))
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] Found {len(prots)} protein entries, {len(clean)} non-empty, {len(unique)} unique accessions")
    return unique

def fasta_iter(path):
    """Yield (header, sequence) tuples from FASTA file (streaming)."""
    with open(path, "r") as fh:
        header = None
        seq_lines = []
        for line in fh:
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq_lines)
                header = line[1:].rstrip("\n")
                seq_lines = []
            else:
                seq_lines.append(line.rstrip("\n"))
        if header is not None:
            yield header, "".join(seq_lines)

def write_ids_file(ids, out_path):
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as fh:
        for a in ids:
            fh.write(a + "\n")
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] Wrote {len(ids)} ids to {out_path}")

def filter_fasta_by_ids(fasta_in, ids_set, fasta_out):
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] Scanning FASTA {fasta_in} and writing matches to {fasta_out}")
    found = 0
    fasta_out.parent.mkdir(parents=True, exist_ok=True)
    ids_remaining = set(ids_set)
    # build small index: map of first token -> set of ids with same first char
    index_first = {}
    for a in ids_set:
        if not a: continue
        key = a.split()[0][0] if a.split()[0] else ""
        index_first.setdefault(key, set()).add(a)
    with open(fasta_out, "w") as out:
        for hdr, seq in fasta_iter(fasta_in):
            if not hdr:
                continue
            first_token = hdr.split()[0]
            matched = False
            # direct first-token match (fast)
            if first_token in ids_set:
                matched = True
            else:
                # restricted candidate search by first character to speed up
                cands = index_first.get(first_token[0] if first_token else "", None)
                if cands:
                    for cand in cands:
                        if cand in hdr:
                            matched = True
                            break
            if matched:
                # write FASTA record (wrap at 60)
                out.write(f">{hdr}\n")
                for i in range(0, len(seq), 60):
                    out.write(seq[i:i+60] + "\n")
                found += 1
                # remove any ids that appear in this header (could be multiple)
                for a in list(ids_remaining):
                    if a in hdr:
                        ids_remaining.discard(a)
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] Wrote {found} sequences to {fasta_out}")
    return ids_remaining

def main():
    if not PARQ.exists():
        print(f"ERROR: parquet file not found: {PARQ}", file=sys.stderr)
        sys.exit(2)
    if not PROTEIN_FA.exists():
        print(f"ERROR: protein FASTA not found: {PROTEIN_FA}", file=sys.stderr)
        sys.exit(3)

    unique_prots = read_unique_proteins(PARQ)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    write_ids_file(unique_prots, OUT_IDS)

    # Filter FASTA: returns set of ids not found
    missing = filter_fasta_by_ids(PROTEIN_FA, set(unique_prots), OUT_FASTA)

    # write missing ids
    with open(OUT_MISSING, "w") as fh:
        for a in sorted(missing):
            fh.write(a + "\n")
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] Missing ids written: {OUT_MISSING} ({len(missing)})")
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] Done.")

if __name__ == "__main__":
    main()
