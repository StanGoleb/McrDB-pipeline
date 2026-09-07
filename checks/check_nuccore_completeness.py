#!/usr/bin/env python3
"""Stage-05 completeness check (run right after 05_fetch_nuccore).

Confirms that every nucleotide in the deduped IPG set actually has a fetched
GenBank file on disk. Writes the missing accessions grouped by assembly (so the
re-fetch is targeted) and exits non-zero if anything is missing.

    python3 checks/check_nuccore_completeness.py --gb-dir $MCRDB_ROOT/data/nuccore/gb_coex
"""
import argparse
import os
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(os.environ.get("MCRDB_ROOT", "."))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ipg-dedup", default=ROOT / "data/ipg/dedup/ipg_dedup_v5.parquet")
    ap.add_argument("--gb-dir", default=ROOT / "data/nuccore",
                    help="scanned recursively for *.gb* (covers gb/, gb_coex/, gb_patch/)")
    ap.add_argument("--report", default=ROOT / "logs/check_nuccore_completeness.txt")
    args = ap.parse_args()

    ipg = pd.read_parquet(args.ipg_dedup)
    wanted = set(ipg["nucleotide"].dropna().astype(str))

    have = set()
    for p in Path(args.gb_dir).rglob("*.gb*"):
        have.add(p.stem)                     # e.g. NZ_AP027937.1
        have.add(p.stem.split(".")[0])       # version-stripped
    present = lambda a: a in have or a.split(".")[0] in have

    missing = sorted(a for a in wanted if not present(a))
    print(f"[nuccore] wanted={len(wanted):,}  GB on disk={len(have):,}  missing={len(missing):,}")

    Path(args.report).parent.mkdir(parents=True, exist_ok=True)
    with open(args.report, "w") as fh:
        if missing:
            sub = ipg[ipg["nucleotide"].astype(str).isin(set(missing))].copy()
            sub["assembly"] = sub["assembly"].fillna("NO_ASSEMBLY")
            for asm, grp in sub.groupby("assembly"):
                fh.write(f"# {asm}\n")
                for n in sorted(set(grp["nucleotide"].astype(str))):
                    fh.write(n + "\n")

    if missing:
        print(f"[nuccore] FAIL {len(missing)} nucleotides not fetched -> {args.report}")
        sys.exit(1)
    print("[nuccore] OK")


if __name__ == "__main__":
    main()
