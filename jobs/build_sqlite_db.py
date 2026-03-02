#!/usr/bin/env python3
import argparse
import sqlite3
from pathlib import Path

import pandas as pd


def main(parquet_path: Path, out_sqlite: Path):
    print("[INFO] Reading Parquet:", parquet_path)
    df = pd.read_parquet(parquet_path)

    print(f"[INFO] Rows: {len(df)}")

    out_sqlite.parent.mkdir(parents=True, exist_ok=True)

    print("[INFO] Creating SQLite DB:", out_sqlite)
    conn = sqlite3.connect(out_sqlite)

    # write table
    df.to_sql(
        "proteins",
        conn,
        if_exists="replace",
        index=False,
        chunksize=10_000
    )

    # primary key
    print("[INFO] Creating primary key")
    conn.execute("""
        CREATE UNIQUE INDEX idx_protein_id
        ON proteins (protein_id)
    """)

    # optional but useful filters
    print("[INFO] Creating secondary indexes")
    conn.execute("CREATE INDEX idx_family ON proteins (mcr_family)")
    conn.execute("CREATE INDEX idx_subfamily ON proteins (mcr_subfamily)")
    conn.execute("CREATE INDEX idx_country ON proteins (country)")
    conn.execute("CREATE INDEX idx_pident ON proteins (pident)")
    conn.execute("CREATE INDEX idx_qcov ON proteins (qcov)")

    conn.commit()
    conn.close()

    print("[DONE] SQLite database built successfully")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--parquet", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()

    main(args.parquet, args.out)
