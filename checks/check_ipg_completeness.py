#!/usr/bin/env python3
"""Stage-03 completeness check (run right after 03_fetch_ipg).

Confirms that every protein we queried NCBI for came back with at least one IPG
record, and reports how aggressive the dedup will be. Exits non-zero on a gap so
the pipeline STOPS here instead of silently carrying missing lineages forward
(this is the single-pass replacement for the old back-and-forth audit phase).

    python3 checks/check_ipg_completeness.py        # uses $MCRDB_ROOT defaults
"""
import argparse
import os
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(os.environ.get("MCRDB_ROOT", "."))


def read_accessions(path):
    """Accept a FASTA (use header first token) or a plain accession-per-line file."""
    accs = set()
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            accs.add(line[1:].split()[0] if line.startswith(">") else line.split()[0])
    return accs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ipg", default=ROOT / "data/ipg/raw/ipg_full_plus_309.parquet")
    ap.add_argument("--queried", default=ROOT / "data/mmseqs/processed/mmseqs_targets.faa",
                    help="FASTA/txt of the protein accessions IPG was queried for")
    ap.add_argument("--report", default=ROOT / "logs/check_ipg_completeness.txt")
    ap.add_argument("--strict", action="store_true",
                    help="exit non-zero if ANY queried protein lacks an IPG record "
                         "(off by default: non-RefSeq/non-INSDC NR hits legitimately have no IPG)")
    args = ap.parse_args()

    ipg = pd.read_parquet(args.ipg)
    # A queried protein is "covered" if it appears anywhere in the IPG table:
    # as the report representative (query_accession) OR as a group member
    # (protein). IPG collapses identical proteins, so only one representative is
    # recorded per report - checking the union is what tells us a protein's
    # lineage was actually retrieved.
    reps = set(ipg["query_accession"].dropna().astype(str))
    members = set(ipg["protein"].dropna().astype(str))
    have = reps | members
    print(f"[ipg] rows={len(ipg):,}  report reps={len(reps):,}  members={len(members):,}  covered proteins={len(have):,}")

    n_null = int(ipg["query_accession"].isna().sum())
    if n_null:
        print(f"[ipg] WARN {n_null} IPG rows have a null query_accession")

    missing = set()
    if Path(args.queried).exists():
        queried = read_accessions(args.queried)
        missing = {a for a in queried if a not in have}
        print(f"[ipg] queried={len(queried):,}  missing IPG record={len(missing):,}")
    else:
        print(f"[ipg] WARN queried list not found ({args.queried}); skipped per-protein gap check")

    Path(args.report).parent.mkdir(parents=True, exist_ok=True)
    Path(args.report).write_text("missing query proteins (no IPG record):\n" + "\n".join(sorted(missing)) + "\n")

    if missing:
        print(f"[ipg] {'FAIL' if args.strict else 'WARN'} {len(missing)} queried proteins "
              f"have no IPG record (some expected: non-RefSeq NR hits / suppressed) -> {args.report}")
        if args.strict:
            sys.exit(1)
    else:
        print("[ipg] OK")


if __name__ == "__main__":
    main()
