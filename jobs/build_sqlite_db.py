#!/usr/bin/env python3
import argparse
import json
import sqlite3
from pathlib import Path
from typing import Dict, Tuple, Optional, List

import pandas as pd


def canonical_short(acc: Optional[str]) -> Optional[str]:
    if acc is None:
        return None
    return str(acc).split("|", 1)[0]


def write_proteins_table(df: pd.DataFrame, out_sqlite: Path):
    """
    Write proteins table to out_sqlite. Create aliases pident/qcov from closest_* if needed,
    then create indexes conditionally (only for columns that exist).
    Uses a short-lived connection for df.to_sql to avoid locking issues.
    """
    out_sqlite.parent.mkdir(parents=True, exist_ok=True)

    # create aliases if necessary
    if "pident" not in df.columns and "closest_pident" in df.columns:
        df["pident"] = df["closest_pident"]
    if "qcov" not in df.columns and "closest_qcov" in df.columns:
        df["qcov"] = df["closest_qcov"]

    print("[INFO] Columns after normalization:", sorted(list(df.columns)))

    print("[INFO] Writing proteins table to SQLite:", out_sqlite)
    try:
        # short-lived connection for the to_sql call
        with sqlite3.connect(out_sqlite) as conn:
            df.to_sql(
                "proteins",
                conn,
                if_exists="replace",
                index=False,
                chunksize=10_000,
            )
    except sqlite3.OperationalError as e:
        if "locked" in str(e).lower():
            raise RuntimeError(
                "SQLite OperationalError: database is locked. "
                "Ensure no other process has the DB file open and retry."
            ) from e
        raise

    # create indexes with a fresh connection (check columns first)
    conn = sqlite3.connect(out_sqlite)
    cur = conn.cursor()
    try:
        cur.execute("PRAGMA synchronous = OFF")
        cur.execute("PRAGMA journal_mode = MEMORY")
    except Exception:
        pass
    conn.commit()

    print("[INFO] Creating indexes on proteins (if columns exist)")
    cols: List[str] = [r[1] for r in cur.execute("PRAGMA table_info(proteins)").fetchall()]

    if "protein_id" in cols:
        cur.execute("CREATE UNIQUE INDEX IF NOT EXISTS idx_protein_id ON proteins (protein_id)")
    if "mcr_family" in cols:
        cur.execute("CREATE INDEX IF NOT EXISTS idx_family ON proteins (mcr_family)")
    if "mcr_subfamily" in cols:
        cur.execute("CREATE INDEX IF NOT EXISTS idx_subfamily ON proteins (mcr_subfamily)")
    if "country" in cols:
        cur.execute("CREATE INDEX IF NOT EXISTS idx_country ON proteins (country)")
    if "pident" in cols:
        cur.execute("CREATE INDEX IF NOT EXISTS idx_pident ON proteins (pident)")
    if "qcov" in cols:
        cur.execute("CREATE INDEX IF NOT EXISTS idx_qcov ON proteins (qcov)")

    conn.commit()
    conn.close()
    print("[OK] proteins table and indexes created →", out_sqlite)


def build_mmseqs_db(mmseqs_path: Path, prot_map: Dict[str, Tuple[str, str]], mmseqs_out: Path):
    """
    Build a separate SQLite database mmseqs_out with table mmseqs_hits:
      (family, subfamily, query, target, pident, qcov, aln_len, qlen)

    prot_map: mapping query accession -> (mcr_family, mcr_subfamily)

    Expected mmseqs convertalis format (as in your pipeline):
      query,target,pident,alnlen,qstart,qend,tstart,tend,evalue,bits,qlen,tlen
    """
    mmseqs_out.parent.mkdir(parents=True, exist_ok=True)
    print("[INFO] Creating mmseqs SQLite DB:", mmseqs_out)

    conn = sqlite3.connect(mmseqs_out)
    cur = conn.cursor()

    # speed-up pragmas for bulk load
    try:
        cur.execute("PRAGMA synchronous = OFF")
        cur.execute("PRAGMA journal_mode = MEMORY")
        cur.execute("PRAGMA temp_store = MEMORY")
    except Exception:
        pass
    conn.commit()

    # IMPORTANT: rebuild from scratch each run (avoid appending old data)
    cur.execute("DROP TABLE IF EXISTS mmseqs_hits")
    conn.commit()

    cur.execute(
        """
        CREATE TABLE mmseqs_hits (
            family TEXT,
            subfamily TEXT,
            query TEXT,
            target TEXT,
            pident REAL,
            qcov REAL,
            aln_len INTEGER,
            qlen INTEGER
        )
        """
    )
    conn.commit()

    # base indexes to help some queries; will create composite index after inserts
    cur.execute("CREATE INDEX IF NOT EXISTS idx_mmseqs_family ON mmseqs_hits (family)")
    cur.execute("CREATE INDEX IF NOT EXISTS idx_mmseqs_subfamily ON mmseqs_hits (subfamily)")
    cur.execute("CREATE INDEX IF NOT EXISTS idx_mmseqs_query ON mmseqs_hits (query)")
    conn.commit()

    batch = []
    batch_size = 5000
    total = 0
    summary_counts: Dict[str, Dict[str, int]] = {}

    print("[INFO] Streaming and importing mmseqs file:", mmseqs_path)
    with mmseqs_path.open("r") as fh:
        for i, ln in enumerate(fh, start=1):
            ln = ln.strip()
            if not ln or ln.startswith("#"):
                continue

            cols = ln.split()
            # need at least through qlen (index 10) for robust qcov
            if len(cols) < 11:
                continue

            # IDs are already canonical in your new pipeline, so keep as-is
            q_id = cols[0]
            t_id = cols[1]

            try:
                pident = float(cols[2])
            except Exception:
                pident = None

            try:
                aln_len = int(cols[3])
            except Exception:
                aln_len = None

            qstart = None
            qend = None
            try:
                qstart = int(cols[4])
                qend = int(cols[5])
            except Exception:
                qstart = None
                qend = None

            qlen = None
            try:
                qlen = int(cols[10])
            except Exception:
                # fallback if format changes
                try:
                    qlen = int(cols[-2])
                except Exception:
                    qlen = None

            # Compute qcov from query span (no clamping; should stay <= 100 for sane inputs)
            qcov = None
            if qlen is not None and qlen > 0 and qstart is not None and qend is not None:
                qspan = abs(qend - qstart) + 1
                qcov = 100.0 * (qspan / qlen)

            # annotate by QUERY (reference) family/subfamily
            q_key = canonical_short(q_id)
            family, subfamily = prot_map.get(q_key or "", ("missing", "missing"))

            batch.append((family, subfamily, q_id, t_id, pident, qcov, aln_len, qlen))

            summary_counts.setdefault(family, {}).setdefault(subfamily, 0)
            summary_counts[family][subfamily] += 1

            if len(batch) >= batch_size:
                cur.executemany(
                    "INSERT INTO mmseqs_hits (family, subfamily, query, target, pident, qcov, aln_len, qlen) VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
                    batch,
                )
                conn.commit()
                total += len(batch)
                batch = []

            if i % 100000 == 0:
                print(f"[INFO] processed {i} lines, inserted so far: {total}")

    if batch:
        cur.executemany(
            "INSERT INTO mmseqs_hits (family, subfamily, query, target, pident, qcov, aln_len, qlen) VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
            batch,
        )
        conn.commit()
        total += len(batch)

    # composite index after inserts (faster bulk load)
    print("[INFO] Creating composite index for fast family/subfamily + pident/qcov queries")
    cur.execute(
        "CREATE INDEX IF NOT EXISTS idx_mmseqs_f_s_p_q_t ON mmseqs_hits (family, subfamily, pident, qcov, target)"
    )
    cur.execute(
        "CREATE INDEX IF NOT EXISTS idx_mmseqs_f_s_pident ON mmseqs_hits (family, subfamily, pident DESC)"
    )

    # switch to WAL for production reads (better concurrency)
    try:
        cur.execute("PRAGMA journal_mode = WAL")
    except Exception:
        pass

    cur.execute("ANALYZE")
    conn.commit()
    conn.close()

    summary_path = mmseqs_out.parent / "mmseqs_summary_counts.json"
    with summary_path.open("w") as fh:
        json.dump(summary_counts, fh, indent=2)

    print(f"[OK] Inserted {total} mmseqs rows into {mmseqs_out}")
    print(f"[OK] Written summary counts → {summary_path}")


def main(
    parquet_path: Path,
    out_sqlite: Path,
    mmseqs_path: Optional[Path] = None,
    mmseqs_out: Optional[Path] = None,
):
    print("[INFO] Reading Parquet:", parquet_path)
    df = pd.read_parquet(parquet_path)
    print(f"[INFO] Rows: {len(df)}")

    # write proteins DB
    write_proteins_table(df, out_sqlite)

    # optionally build separate mmseqs DB
    if mmseqs_path is not None:
        if not mmseqs_path.exists():
            print(f"[WARN] mmseqs file not found: {mmseqs_path} — skipping mmseqs import")
            return

        # build prot_map from dataframe (accession -> (mcr_family, mcr_subfamily))
        prot_map: Dict[str, Tuple[str, str]] = {}
        for _, r in df.iterrows():
            acc = canonical_short(r.get("protein_accession"))
            if acc is None:
                continue
            fam = r.get("mcr_family") or "missing"
            sub = r.get("mcr_subfamily") or "missing"
            prot_map[str(acc)] = (fam, sub)

        if mmseqs_out is None:
            mmseqs_out = out_sqlite.parent / "mmseqs_index.sqlite"

        build_mmseqs_db(mmseqs_path, prot_map, mmseqs_out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--parquet", required=True, type=Path)
    ap.add_argument(
        "--out",
        required=True,
        type=Path,
        help="proteins.sqlite output path (will contain proteins table)",
    )
    ap.add_argument("--mmseqs", required=False, type=Path, help="optional mmseqs .m8 file to import")
    ap.add_argument(
        "--mmseqs-out",
        required=False,
        type=Path,
        help="optional path for mmseqs sqlite output (default: same dir/mmseqs_index.sqlite)",
    )
    args = ap.parse_args()
    main(args.parquet, args.out, args.mmseqs, args.mmseqs_out)
