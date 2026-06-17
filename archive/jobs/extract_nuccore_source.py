#!/usr/bin/env python
import argparse
from pathlib import Path
from Bio import SeqIO
import pandas as pd

def normalize_value(v):
    if isinstance(v, list):
        return ";".join(str(x) for x in v)
    return v

def extract_source_features(gb_path: Path):
    rows = []
    try:
        for rec in SeqIO.parse(gb_path, "genbank"):
            for f in rec.features:
                if f.type == "source":
                    qualifiers = {
                        k: normalize_value(v)
                        for k, v in f.qualifiers.items()
                    }
                    row = {
                        "accession": rec.id,
                        "gb_file": gb_path.name,
                        **qualifiers
                    }
                    rows.append(row)
    except Exception as e:
        rows.append({
            "accession": None,
            "gb_file": gb_path.name,
            "error": str(e)
        })
    return rows

def main(gbdir: Path, out: Path):
    gb_files = list(gbdir.rglob("*.gb"))
    print(f"Found {len(gb_files)} GenBank files", flush=True)

    all_rows = []
    record_count = 0

    for gb in gb_files:
        rows = extract_source_features(gb)
        all_rows.extend(rows)
        record_count += len(rows)

        if record_count % 100 == 0:
            print(f"[progress] extracted {record_count} source records", flush=True)

    print(f"Total source records: {record_count}", flush=True)
    print("Creating DataFrame", flush=True)

    df = pd.DataFrame(all_rows)

    print(f"Writing parquet: {out}", flush=True)
    df.to_parquet(out, index=False)

    print("DONE", flush=True)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--gbdir", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    main(args.gbdir, args.out)
