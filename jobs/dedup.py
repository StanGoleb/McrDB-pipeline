#!/usr/bin/env python3
"""One row per observation.

A duplicate is the same biological observation recorded twice. The same gene in
a different isolate is a clone and is kept. Three rules, applied in this order:

  1. the same locus on the twin records of one sequence. NCBI issues a genome
     both an INSDC and a RefSeq accession (X and NZ_X, GCA_ and GCF_), so the
     locus appears twice. Grouped on the nucleotide core (the accession without
     its RefSeq prefix and version), the strand and the end that carries the
     stop codon; the RefSeq row survives. The start is left out of the key
     because RefSeq re-annotation can move it: the INSDC and RefSeq copies of
     one gene then differ by a few codons at the start and share the stop.
     Two different genes cannot end on the same stop codon of one strand, so
     the key still separates every distinct locus.
  2. the same locus repeated across the contigs of one assembly. A locus that
     falls on several WGS contigs of one assembly is one observation. Grouped on
     assembly, start, stop and strand; the first survivor is kept.
  3. RefSeqGene. An NG_ record is a curated reference copy of a gene, not an
     isolate. Dropped when the same protein is also on a genomic record.

What none of them catch: a complete replicon whose RefSeq copy was renamed
rather than prefixed (CP… against NC…). Those cores differ, the coordinates
differ, and nothing in the record links them.

Every accession folded into a surviving row is kept on it as a cross-reference,
so nothing is lost, only collapsed.
"""
import argparse
import json

import pandas as pd


def nuc_core(acc):
    """Nucleotide accession without its RefSeq prefix and version."""
    s = "" if acc is None else str(acc)
    for p in ("NZ_", "NC_", "NG_"):
        if s.startswith(p):
            s = s[len(p):]
            break
    return s.split(".", 1)[0]


def source_db(acc):
    n = "" if acc is None else str(acc)
    if n.startswith("NG_"):
        return "RefSeqGene"
    if n.startswith(("NZ_", "NC_")):
        return "RefSeq"
    return "INSDC"


def stop_end(start, stop, strand):
    """Coordinate of the end that carries the stop codon."""
    return start if str(strand) == "-" else stop


def tier(protein, nucleotide, assembly):
    """Lower survives. RefSeq genomic, then INSDC, then RefSeqGene; within a
    tier a WP_ protein accession first, so the surviving row is the one the
    other records point at."""
    n = str(nucleotide or "")
    a = str(assembly or "")
    if n.startswith(("NZ_", "NC_")) or a.startswith("GCF_"):
        base = 0
    elif n.startswith("NG_"):
        base = 2
    else:
        base = 1
    return (base, 0 if str(protein or "").startswith("WP_") else 1)


def dedup(df):
    d = df.copy().reset_index(drop=True)
    d["_core"] = d["nucleotide"].map(nuc_core)
    d["_stop_end"] = [stop_end(a, b, s) for a, b, s in zip(d["start"], d["stop"], d["strand"])]
    d["_tier"] = [tier(p, n, a) for p, n, a in zip(d["protein"], d["nucleotide"], d["assembly"])]
    d["_has_asm"] = d["assembly"].notna() & (d["assembly"].astype(str).str.len() > 0)

    # who each dropped row is represented by, so its accessions travel with it
    represented_by = {}
    dropped = pd.Series(False, index=d.index)
    counts = {}

    def collapse(keys, rule):
        n = 0
        # Rows missing a key take no part. Left to groupby, they do in pandas
        # 2.x, whose .groups ignores dropna: every record without an assembly
        # then shares one key, and clones on unrelated plasmids that happen to
        # sit at the same coordinates collapse into one.
        alive = d[~dropped].dropna(subset=keys)
        for _, idx in alive.groupby(keys).groups.items():
            if len(idx) < 2:
                continue
            order = sorted(idx, key=lambda i: d.at[i, "_tier"])
            keep = order[0]
            for i in order[1:]:
                represented_by[i] = keep
                dropped.at[i] = True
                n += 1
        counts[rule] = n

    collapse(["_core", "strand", "_stop_end"], "twin records of one sequence")
    collapse(["assembly", "start", "stop", "strand"], "repeat across the contigs of one assembly")

    # rule 3: RefSeqGene rows whose protein is also on a genomic record
    genomic = set(
        d.loc[~dropped & ~d["nucleotide"].astype(str).str.startswith("NG_"), "protein"].astype(str)
    )
    n3 = 0
    for i in d.index[~dropped]:
        if str(d.at[i, "nucleotide"]).startswith("NG_") and str(d.at[i, "protein"]) in genomic:
            host = d.index[
                (~dropped)
                & (d["protein"].astype(str) == str(d.at[i, "protein"]))
                & (~d["nucleotide"].astype(str).str.startswith("NG_"))
            ]
            if len(host):
                represented_by[i] = host[0]
                dropped.at[i] = True
                n3 += 1
    counts["RefSeqGene copy of a gene already on a genome"] = n3

    # cross-references: follow each dropped row to the row that survived for it
    folded = {i: [i] for i in d.index[~dropped]}
    for i, keep in represented_by.items():
        while keep in represented_by:
            keep = represented_by[keep]
        folded.setdefault(keep, [keep]).append(i)

    kept = d[~dropped].drop(columns=["_core", "_stop_end", "_tier", "_has_asm"]).copy()
    kept["source_protein_accessions"] = [
        json.dumps(sorted({str(d.at[j, "protein"]) for j in folded[i] if pd.notna(d.at[j, "protein"])}))
        for i in kept.index
    ]
    kept["source_nucleotide_accessions"] = [
        json.dumps(sorted({str(d.at[j, "nucleotide"]) for j in folded[i] if pd.notna(d.at[j, "nucleotide"])}))
        for i in kept.index
    ]
    kept["source_dbs"] = [
        json.dumps(sorted({source_db(d.at[j, "nucleotide"]) for j in folded[i]}))
        for i in kept.index
    ]
    def resolve(i):
        while i in represented_by:
            i = represented_by[i]
        return i

    return kept, counts, dropped, resolve


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    full = pd.read_parquet(args.inp)
    kept, counts, dropped, _resolve = dedup(full)

    print(f"in  : {len(full):,} rows")
    for rule, n in counts.items():
        print(f"  -{n:>7,}  {rule}")
    print(f"out : {len(kept):,} rows  ({100 * dropped.sum() / max(1, len(full)):.1f}% removed)")

    # every dropped row must end up represented by a row that survived
    kept_idx = set(kept.index)
    orphan = sum(1 for i in dropped.index[dropped] if _resolve(i) not in kept_idx)
    print(f"check: dropped rows with no surviving representative = {orphan} (must be 0)")

    asm = full["assembly"].dropna().astype(str)
    print(f"check: distinct assemblies in={asm.nunique():,} out={kept['assembly'].dropna().astype(str).nunique():,} (clones are kept)")
    if orphan:
        raise SystemExit("dedup dropped a row without a representative")

    from pathlib import Path
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    kept.to_parquet(args.out, index=False)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
