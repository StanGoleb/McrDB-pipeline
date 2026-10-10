#!/usr/bin/env python3
"""Align every distinct mcr protein against every other.

The 29,687 records hold 1,454 distinct sequences, and the question the
candidate chapter asks is a question about those: do the records no family
claims form groups of their own, and where do those groups sit relative to the
named families? Answering it needs the distances between all of them, not each
one's distance to the nearest reference, which is what the protein table
already stores and which says nothing about how two candidates relate.

One row per aligned pair, both directions as MMseqs2 reports them. Pairs too
far apart to align are absent rather than zero, and the figure that reads this
treats an absent pair as maximally distant.

Usage:
  python3 jobs/ava_unique_proteins.py proteins.sqlite out.m8
          [--identity 0.2] [--coverage 0.5] [--sensitivity 7.5] [--mmseqs mmseqs]
"""
import argparse
import os
import shutil
import sqlite3
import subprocess
import sys
import tempfile


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("db")
    ap.add_argument("out")
    ap.add_argument("--identity", type=float, default=0.2,
                    help="floor on reported identity; below this a pair is left unaligned")
    ap.add_argument("--coverage", type=float, default=0.5)
    ap.add_argument("--sensitivity", type=float, default=7.5)
    ap.add_argument("--mmseqs", default="mmseqs")
    ap.add_argument("--tmp", default=None)
    a = ap.parse_args()

    if not shutil.which(a.mmseqs):
        sys.exit(f"[FATAL] {a.mmseqs} not on PATH")

    con = sqlite3.connect(f"file:{a.db}?mode=ro", uri=True)
    # One representative record per distinct sequence, and the record chosen is
    # the one the figure will label, so it has to be stable: lowest id wins.
    rows = con.execute(
        "SELECT MIN(mcrdb_id), src_protein_sequence FROM proteins "
        "WHERE src_protein_sequence IS NOT NULL AND TRIM(src_protein_sequence) <> '' "
        "GROUP BY src_protein_sequence").fetchall()
    print(f"[INFO] {len(rows):,} distinct sequences")

    work = a.tmp or tempfile.mkdtemp(prefix="ava-")
    os.makedirs(work, exist_ok=True)
    faa = os.path.join(work, "unique.faa")
    with open(faa, "w") as fh:
        for mid, seq in rows:
            fh.write(f">{mid}\n{seq}\n")

    cmd = [a.mmseqs, "easy-search", faa, faa, a.out, os.path.join(work, "tmp"),
           "-s", str(a.sensitivity), "--min-seq-id", str(a.identity),
           "-c", str(a.coverage), "--cov-mode", "0", "-e", "10",
           "--max-seqs", str(len(rows)),
           "--format-output", "query,target,pident,qcov", "-v", "1"]
    print("[INFO] " + " ".join(cmd))
    subprocess.run(cmd, check=True)

    n = sum(1 for _ in open(a.out))
    full = len(rows) ** 2
    print(f"[DONE] {n:,} aligned pairs of {full:,} possible "
          f"({n / full * 100:.1f}%) -> {a.out}")


if __name__ == "__main__":
    sys.exit(main())
