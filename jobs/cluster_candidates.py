#!/usr/bin/env python3
"""Cluster the candidates that fall below every family threshold.

These are the records whose closest reference is too far for any family to
claim them, so the question is not which family they belong to but whether they
form groups of their own. Clustering their sequences answers it, and the groups
that come out are what the results read as reservoirs: one of Aeromonas, one of
Shewanella, one of Moraxella.

Clustering is on identity alone, at the threshold given by --identity, with the
coverage the flank clustering uses. The candidate set is defined by the
thresholds file, so the two steps have to be run in that order; a record counts
as a candidate when the depositor named no family and its identity to the
closest reference clears no family's threshold.

Writes the same two-column representative-to-member table MMseqs2 produces, so
a cluster is read off column 1.

Usage:
  python3 jobs/cluster_candidates.py proteins.sqlite thresholds.json out.tsv
          [--identity 0.8] [--coverage 0.8] [--mmseqs mmseqs] [--tmp DIR]
"""
import argparse
import json
import os
import shutil
import sqlite3
import subprocess
import sys
import tempfile
from collections import Counter


def candidates(db, thresholds):
    """Records with no family from the depositor that clear no family's threshold."""
    con = sqlite3.connect(db)
    rows = con.execute(
        "SELECT mcrdb_id, mcrdb_closest_family, mcrdb_closest_pident, src_protein_sequence "
        "FROM proteins WHERE src_mcr_family = 'missing' "
        "AND src_protein_sequence IS NOT NULL AND TRIM(src_protein_sequence) <> ''").fetchall()
    out, within = [], 0
    for mid, fam, pid, seq in rows:
        thr = thresholds.get(fam)
        if pid is not None and thr is not None and pid >= thr:
            within += 1
            continue
        out.append((mid, seq))
    return out, within, len(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("db")
    ap.add_argument("thresholds")
    ap.add_argument("out")
    ap.add_argument("--identity", type=float, default=0.8)
    ap.add_argument("--coverage", type=float, default=0.8)
    ap.add_argument("--cov-mode", default="0")
    ap.add_argument("--mmseqs", default="mmseqs")
    ap.add_argument("--tmp", default=None)
    a = ap.parse_args()

    if not shutil.which(a.mmseqs):
        sys.exit(f"[FATAL] {a.mmseqs} not on PATH")

    thr = json.load(open(a.thresholds))
    cand, within, total = candidates(a.db, thr)
    print(f"[INFO] {total:,} records with no family from the depositor")
    print(f"[INFO] {within:,} clear a family threshold, {len(cand):,} clear none - these are clustered")

    work = a.tmp or tempfile.mkdtemp(prefix="cand-")
    os.makedirs(work, exist_ok=True)
    faa = os.path.join(work, "candidates.faa")
    with open(faa, "w") as fh:
        for mid, seq in cand:
            fh.write(f">{mid}\n{seq}\n")

    pref = os.path.join(work, "clust")
    cmd = [a.mmseqs, "easy-cluster", faa, pref, os.path.join(work, "tmp"),
           "--min-seq-id", str(a.identity), "-c", str(a.coverage),
           "--cov-mode", a.cov_mode, "-v", "1"]
    print("[INFO] " + " ".join(cmd))
    subprocess.run(cmd, check=True)

    shutil.copy(f"{pref}_cluster.tsv", a.out)
    sizes = Counter()
    with open(a.out) as fh:
        for line in fh:
            rep = line.split("\t")[0]
            sizes[rep] += 1
    n_single = sum(1 for v in sizes.values() if v == 1)
    top = sorted(sizes.values(), reverse=True)
    covered = sum(top[:4]) / max(sum(top), 1) * 100
    print(f"\n[DONE] {sum(sizes.values()):,} members in {len(sizes):,} clusters, "
          f"{n_single} singletons")
    print(f"[DONE] four largest {top[:4]} cover {covered:.0f}% of the members")
    print(f"[DONE] written to {a.out}")


if __name__ == "__main__":
    sys.exit(main())
