#!/usr/bin/env python3
"""Prepare the vConTACT2 input from the geNomad output.

  --target virus    the contigs geNomad assigns to virus that carry mcr
  --target plasmid  the mcr plasmids of at least PLASMID_MIN_BP, dereplicated

The plasmid set has to be dereplicated first: the large mcr replicons are
near-identical across isolates, so clustering all of them asks the same question
thousands of times of what is effectively one plasmid. Each plasmid is reduced
to the set of protein clusters it carries and plasmids whose sets agree at
DEREP_JACCARD are represented by the one carrying the most clusters.

Writes proteins.faa and gene2genome.csv into the output directory, and for the
plasmid target derep_map.tsv alongside them.
"""
import argparse
import csv
import os
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

ROOT = Path(os.environ["MCRDB_ROOT"])
GENOMAD = ROOT / "data/results/genomad"
IPG = ROOT / "data/ipg/dedup/ipg_dedup.parquet"
PLASMID_MIN_BP = int(os.environ.get("PLASMID_MIN_BP", "50000"))
JACCARD = float(os.environ.get("DEREP_JACCARD", "0.9"))


def bare(acc):
    """Accession without its version. The summary tables and the protein file do
    not always carry the same version of the same record, and matching the two
    verbatim silently dropped 41 of 259 contigs."""
    return str(acc).split("|", 1)[0].rsplit(".", 1)[0]


def genomad_file(suffix):
    hits = sorted(GENOMAD.rglob(f"*_{suffix}"))
    if not hits:
        sys.exit(f"missing geNomad output: *_{suffix} under {GENOMAD}")
    return hits[0]


def wanted_contigs(target):
    """The contigs to cluster, and their lengths, from geNomad's own summary."""
    summary = pd.read_csv(genomad_file(f"{target}_summary.tsv"), sep="\t")
    mcr = set(pd.read_parquet(IPG, columns=["nucleotide"])["nucleotide"].map(bare))
    keep = {}
    for r in summary.itertuples(index=False):
        c = bare(r.seq_name)
        if c not in mcr:
            continue
        length = int(getattr(r, "length", 0) or 0)
        if target == "plasmid" and length < PLASMID_MIN_BP:
            continue
        keep[c] = length
    print(f"{target} contigs carrying mcr: {len(keep):,}"
          + (f" at >= {PLASMID_MIN_BP:,} bp" if target == "plasmid" else ""))
    return keep


def subset_proteins(faa_in, wanted, faa_out):
    rows, kept, keep = [], 0, False
    with open(faa_in) as fh, open(faa_out, "w") as out:
        for line in fh:
            if line.startswith(">"):
                pid = line[1:].split()[0]
                keep = bare(pid.rsplit("_", 1)[0]) in wanted
                if keep:
                    out.write(">" + pid + "\n")     # drop the gene-call comment
                    rows.append((pid, bare(pid.rsplit("_", 1)[0])))
                    kept += 1
            elif keep:
                out.write(line)
    print(f"proteins kept: {kept:,}   genomes: {len({c for _, c in rows}):,}")
    return rows


def dereplicate(faa, out_dir, rows):
    """Cluster the proteins, then collapse plasmids with the same cluster content."""
    clust = out_dir / "clust"
    subprocess.run(
        ["mmseqs", "easy-linclust", str(faa), str(clust), str(out_dir / "tmp"),
         "--min-seq-id", "0.5", "-c", "0.8", "--cov-mode", "0",
         "--threads", os.environ.get("SLURM_CPUS_PER_TASK", "8"), "-v", "1"],
        check=True,
    )
    member_cluster = {}
    with open(f"{clust}_cluster.tsv") as fh:
        for line in fh:
            a = line.rstrip("\n").split("\t")
            if len(a) == 2:
                member_cluster[a[1]] = a[0]

    sig = defaultdict(set)
    for pid, cl in member_cluster.items():
        sig[pid.rsplit("_", 1)[0]].add(cl)
    print(f"[derep] {len(sig):,} plasmids, {len(set(member_cluster.values())):,} protein clusters")

    order = sorted(sig, key=lambda c: -len(sig[c]))
    index = defaultdict(set)
    for c in order:
        for cl in sig[c]:
            index[cl].add(c)
    assigned, reps = {}, []
    for c in order:
        if c in assigned:
            continue
        reps.append(c)
        assigned[c] = c
        cand = set()
        for cl in sig[c]:
            cand |= index[cl]
        for other in cand:
            if other in assigned:
                continue
            inter = len(sig[c] & sig[other])
            if inter and inter / (len(sig[c]) + len(sig[other]) - inter) >= JACCARD:
                assigned[other] = c
    print(f"[derep] {len(reps):,} representatives at Jaccard >= {JACCARD}")

    with open(out_dir / "derep_map.tsv", "w") as fh:
        fh.write("plasmid\trepresented_by\n")
        for c, r in sorted(assigned.items()):
            fh.write(f"{c}\t{r}\n")

    repset = set(reps)
    kept_rows, keep = [], False
    with open(faa) as fh, open(out_dir / "proteins.faa", "w") as out:
        for line in fh:
            if line.startswith(">"):
                pid = line[1:].split()[0]
                keep = pid.rsplit("_", 1)[0] in repset
                if keep:
                    out.write(">" + pid + "\n")
                    kept_rows.append((pid, pid.rsplit("_", 1)[0]))
            elif keep:
                out.write(line)
    return kept_rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", choices=("virus", "plasmid"), default="virus")
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    wanted = wanted_contigs(args.target)
    faa_in = genomad_file(f"{args.target}_proteins.faa")

    if args.target == "plasmid":
        staged = args.out / "proteins_all.faa"
        rows = subset_proteins(faa_in, wanted, staged)
        rows = dereplicate(staged, args.out, rows)
    else:
        rows = subset_proteins(faa_in, wanted, args.out / "proteins.faa")

    with open(args.out / "gene2genome.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["protein_id", "contig_id", "keywords"])
        w.writerows((pid, contig, "None") for pid, contig in rows)
    print(f"wrote {args.out}/proteins.faa and gene2genome.csv ({len(rows):,} proteins)")


if __name__ == "__main__":
    main()
