#!/usr/bin/env python3
"""Stage-06 consistency check (run right after 06_parse_nuccore).

Confirms the parse step neither lost contigs nor invented orphans:
  * every nucleotide present in the deduped IPG set appears in the parsed output
    (nothing silently dropped between fetch and parse), and
  * parsed sequences are not orphaned from the IPG metadata beyond a small
    tolerance (catches accidental mismatches / wrong-record parses).
Exits non-zero if coverage is incomplete or the orphan fraction is too high.

    python3 checks/check_parse_consistency.py --parsed $MGR_ROOT/data/.../parsed_meta.parquet
"""
import argparse
import os
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(os.environ.get("MGR_ROOT", "."))


def parsed_nucleotides(path):
    """Pull nucleotide IDs from a parsed parquet (column 'nucleotide') or a FASTA/FNA."""
    p = Path(path)
    if p.suffix in (".parquet", ".pq"):
        df = pd.read_parquet(p)
        col = "nucleotide" if "nucleotide" in df.columns else df.columns[0]
        return set(df[col].dropna().astype(str))
    ids = set()
    with open(p) as fh:
        for line in fh:
            if line.startswith(">"):
                ids.add(line[1:].split()[0])
    return ids


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parsed", default=ROOT / "data/assemblies_3101/parsed/nuccore_contigs.fna",
                    help="parsed contig output (parquet with a 'nucleotide' column, or a FASTA/FNA)")
    ap.add_argument("--ipg-dedup", default=ROOT / "data/ipg/dedup/ipg_dedup_v5.parquet")
    ap.add_argument("--max-orphan-frac", type=float, default=0.05)
    ap.add_argument("--report", default=ROOT / "logs/check_parse_consistency.txt")
    args = ap.parse_args()

    ipg = pd.read_parquet(args.ipg_dedup)
    wanted = {a.split(".")[0] for a in ipg["nucleotide"].dropna().astype(str)}      # version-stripped
    parsed = {a.split(".")[0] for a in parsed_nucleotides(args.parsed)}

    not_parsed = sorted(wanted - parsed)       # in IPG but missing from the parse
    orphans = sorted(parsed - wanted)          # parsed but not in IPG metadata
    orphan_frac = len(orphans) / max(1, len(parsed))
    print(f"[parse] ipg nucleotides={len(wanted):,}  parsed={len(parsed):,}  "
          f"not-parsed={len(not_parsed):,}  orphans={len(orphans):,} ({orphan_frac:.1%})")

    Path(args.report).parent.mkdir(parents=True, exist_ok=True)
    with open(args.report, "w") as fh:
        fh.write("# in IPG but not parsed\n" + "\n".join(not_parsed) + "\n")
        fh.write("# parsed but orphaned from IPG\n" + "\n".join(orphans) + "\n")

    bad = bool(not_parsed) or orphan_frac > args.max_orphan_frac
    if bad:
        print(f"[parse] FAIL coverage/orphan issue -> {args.report}")
        sys.exit(1)
    print("[parse] OK")


if __name__ == "__main__":
    main()
