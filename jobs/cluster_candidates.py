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

With --ssn it also writes the similarity network the results chapter draws: the
reference proteins and one representative of every cluster, searched all against
all. The network is what the candidate chapter argues from, so it is built here,
from the clusters this run produced, and not by hand afterwards.

Usage:
  python3 jobs/cluster_candidates.py proteins.sqlite thresholds.json out.tsv
          [--identity 0.8] [--coverage 0.8] [--mmseqs mmseqs] [--tmp DIR]
          [--ssn PREFIX --references ref116.fasta]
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

# The network needs a score for every pair, including the distant ones that end
# up without an edge, so the search is exhaustive and the e-value is left open.
# Which pairs become edges is decided when the figure is drawn, not here.
SSN_SEARCH = ["--exhaustive-search", "1", "-e", "1000", "--alignment-mode", "3",
              "--shuffle", "0", "--sort-results", "1",
              "--format-output", "query,target,pident,alnlen,qcov,tcov,evalue,bits"]


def candidates(db, thresholds):
    """Records with no family from the depositor that clear no family's threshold.

    Ordered by identifier: set cover is greedy, so the order the sequences reach
    it decides which of two equal candidates becomes a representative. Taking
    the order from the identifiers rather than from the row layout keeps the
    clusters a property of the data."""
    con = sqlite3.connect(db)
    rows = con.execute(
        "SELECT mcrdb_id, mcrdb_closest_family, mcrdb_closest_pident, src_protein_sequence "
        "FROM proteins WHERE src_mcr_family = 'missing' "
        "AND src_protein_sequence IS NOT NULL AND TRIM(src_protein_sequence) <> '' "
        "ORDER BY mcrdb_id").fetchall()
    out, within = [], 0
    for mid, fam, pid, seq in rows:
        thr = thresholds.get(fam)
        if pid is not None and thr is not None and pid >= thr:
            within += 1
            continue
        out.append((mid, seq))
    return out, within, len(rows)


def read_fasta(path):
    name, buf = None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                yield name, "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name:
        yield name, "".join(buf)


def reference_labels(db):
    """Subfamily and family of each reference, read from its own record. The
    references are nr proteins themselves, so the database already names them;
    accessions the deduplication folded into a row count as that row."""
    con = sqlite3.connect(db)
    out = {}
    for acc, folded, sub, fam in con.execute(
            "SELECT src_protein_accession, mcrdb_source_protein_accessions, "
            "src_mcr_subfamily, src_mcr_family FROM proteins"):
        clean = lambda v: "" if v in (None, "", "missing") else v
        for a in {acc, *json.loads(folded or "[]")}:
            if a and not out.get(a, ("", ""))[0]:
                out[a] = (clean(sub), clean(fam))
    return out


def build_ssn(db, references, reps, work, prefix, mmseqs, threads):
    """The network of the results chapter: the references and one representative
    per cluster, all against all. A cluster enters the network as a single node,
    so the picture shows how the clusters sit against the named families rather
    than how many records each holds."""
    refs = list(read_fasta(references))
    faa = os.path.join(work, "ssn_in.faa")
    with open(faa, "w") as fh:
        for name, seq in refs:
            fh.write(f">{name}\n{seq}\n")
        for mid, seq in reps:
            fh.write(f">{mid}\n{seq}\n")

    raw = os.path.join(work, "ssn_raw.m8")
    cmd = [mmseqs, "easy-search", faa, faa, raw,
           os.path.join(work, "ssn_tmp"), *SSN_SEARCH, "--threads", str(threads)]
    print("[INFO] " + " ".join(cmd))
    subprocess.run(cmd, check=True)
    # Same reason as the cluster table: the rows come back in thread order.
    with open(raw) as fh:
        rows = sorted(line for line in fh if line.strip())
    with open(f"{prefix}_ava.m8", "w") as fh:
        fh.writelines(rows)

    labels = reference_labels(db)
    with open(f"{prefix}_nodes.tsv", "w") as fh:
        fh.write("id\tkind\tsubfamily\tfamily\n")
        for name, _ in refs:
            sub, fam = labels.get(name, ("", ""))
            fh.write(f"{name}\treference\t{sub}\t{fam}\n")
        for mid, _ in reps:
            fh.write(f"{mid}\tcluster\t\t\n")
    unnamed = [n for n, _ in refs if not labels.get(n, ("", ""))[1]]
    if unnamed:
        print(f"[WARN] {len(unnamed)} references with no family in the database: {unnamed[:5]}")
    print(f"[DONE] network of {len(refs)} references and {len(reps)} cluster "
          f"representatives, written to {prefix}_nodes.tsv and {prefix}_ava.m8")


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
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--ssn", default=None,
                    help="prefix for the similarity network: <prefix>_nodes.tsv and <prefix>_ava.m8")
    ap.add_argument("--references", default=None,
                    help="the reference proteins, needed with --ssn")
    a = ap.parse_args()
    if a.ssn and not a.references:
        sys.exit("[FATAL] --ssn needs --references")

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
    # The three flags after the clustering criteria are what make the run
    # repeatable. MMseqs2 shuffles the input database by default and returns
    # prefilter results in the order the threads finish, and set cover is
    # greedy, so without them two runs on identical input split the small
    # clusters differently.
    cmd = [a.mmseqs, "easy-cluster", faa, pref, os.path.join(work, "tmp"),
           "--min-seq-id", str(a.identity), "-c", str(a.coverage),
           "--cov-mode", a.cov_mode,
           "--shuffle", "0", "--sort-results", "1", "--threads", str(a.threads),
           "-v", "1"]
    print("[INFO] " + " ".join(cmd))
    subprocess.run(cmd, check=True)

    # MMseqs2 writes the pairs in the order the threads finish. Sorting them
    # makes two runs on the same input the same file, not only the same clusters.
    with open(f"{pref}_cluster.tsv") as fh:
        pairs = sorted(line.rstrip("\n").split("\t")[:2] for line in fh if line.strip())
    with open(a.out, "w") as fh:
        for rep, member in pairs:
            fh.write(f"{rep}\t{member}\n")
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

    if a.ssn:
        seq_of = dict(cand)
        reps = [(r, seq_of[r]) for r in sorted(sizes)]
        os.makedirs(os.path.dirname(os.path.abspath(a.ssn)) or ".", exist_ok=True)
        build_ssn(a.db, a.references, reps, work, a.ssn, a.mmseqs, a.threads)


if __name__ == "__main__":
    sys.exit(main())
