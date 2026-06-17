#!/usr/bin/env python3
"""Clean, conservative IPG-level dedup (stage 04).

Removes ONLY genuine within-sample redundancy, never collapses clones, never
drops the last representative of a locus:

  * asm_core(assembly) = numeric core shared by a GCF_/GCA_ pair (same physical
    assembly). RefSeq (GCF_) is NCBI's curated re-annotation of the INSDC (GCA_)
    copy, so for the SAME locus we keep the RefSeq row and drop the GenBank one.
  * Step 1 (GCF>GCA at same locus): group by (asm_core, start, stop, strand);
    if a group has BOTH a RefSeq and a GenBank row, drop the GenBank row(s).
    Because we require a RefSeq row to be present in the very same group, the
    gene is never lost - its RefSeq twin survives.
  * Step 2 (multi-contig repeat in one assembly): among survivors, the same
    locus on several WGS contigs of the SAME full assembly is one observation;
    keep one row per (assembly, start, stop, strand).
  * Different asm_core = different isolate = CLONE = kept.
  * Rows with no assembly are passed through untouched (deduped later at the
    sequence layer in refactor_transform: protein_sequence + nuc_core).
"""
import argparse
import pandas as pd


def asm_core(a):
    a = "" if a is None else str(a)
    return a.split("_", 1)[1] if "_" in a else a


def is_refseq(assembly, nucleotide):
    asm = "" if assembly is None else str(assembly)
    nuc = "" if nucleotide is None else str(nucleotide)
    return asm.startswith("GCF_") or nuc[:3] in ("NZ_", "NC_", "NG_")


def dedup_ipg(df):
    d = df.copy()
    d["_core"] = d["assembly"].map(asm_core)
    d["_rs"] = [is_refseq(a, n) for a, n in zip(d["assembly"], d["nucleotide"])]
    d["_has_asm"] = d["assembly"].notna() & (d["assembly"].astype(str).str.len() > 0)

    drop = pd.Series(False, index=d.index)
    wa = d[d["_has_asm"]]

    # Step 1: GCF over GCA at the same locus
    for _, idx in wa.groupby(["_core", "start", "stop", "strand"]).groups.items():
        g = d.loc[idx]
        if g["_rs"].any() and (~g["_rs"]).any():
            drop.loc[g.index[~g["_rs"]]] = True

    # Step 2: collapse multi-contig repeats of one locus within one full assembly
    survivors = d[d["_has_asm"] & ~drop]
    dup2 = survivors.duplicated(subset=["assembly", "start", "stop", "strand"], keep="first")
    drop.loc[survivors.index[dup2]] = True

    kept = d[~drop].drop(columns=["_core", "_rs", "_has_asm"])
    return kept, drop


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", default="data/ipg/raw/ipg_full_plus_309.parquet")
    ap.add_argument("--out", default=None, help="write deduped parquet here")
    ap.add_argument("--compare", default=None, help="existing dedup (e.g. ipg_dedup_v5.parquet) to diff against")
    args = ap.parse_args()

    full = pd.read_parquet(args.inp)
    kept, drop = dedup_ipg(full)
    print("IN  rows : %6d" % len(full))
    print("OUT rows : %6d  (dropped %d, %.1f%%)" % (len(kept), int(drop.sum()), 100 * drop.sum() / len(full)))

    # safety: every dropped row's locus still has a surviving representative
    full2 = full.copy()
    full2["_core"] = full2["assembly"].map(asm_core)
    kept_loci = set(map(tuple, kept.assign(_core=kept["assembly"].map(asm_core))[["_core", "start", "stop", "strand"]].astype(str).values))
    dropped = full2[drop]
    lost = [t for t in map(tuple, dropped[["_core", "start", "stop", "strand"]].astype(str).values) if t not in kept_loci]
    print("safety  : dropped rows whose locus has NO survivor = %d (must be 0)" % len(lost))
    # clones preserved: distinct asm_core count unchanged
    print("distinct asm_core: IN=%d  OUT=%d (clones kept if equal-ish)" % (
        full2["_core"].nunique(), kept.assign(_core=kept["assembly"].map(asm_core))["_core"].nunique()))

    if args.compare:
        v = pd.read_parquet(args.compare)
        kkeys = set(map(tuple, kept[["protein", "nucleotide"]].astype(str).values))
        vkeys = set(map(tuple, v[["protein", "nucleotide"]].astype(str).values))
        print("\n=== DIFF vs %s (rows=%d) ===" % (args.compare, len(v)))
        print("both kept            : %d" % len(kkeys & vkeys))
        print("clean drops, v5 kept : %d  (extra redundancy v5 left in)" % len(vkeys - kkeys))
        print("v5 drops, clean kept : %d  (v5 removed, we keep)" % len(kkeys - vkeys))
        # show a few of each
        full_k = full.assign(_k=list(map(tuple, full[["protein", "nucleotide"]].astype(str).values)))
        cols = ["query_accession", "protein", "organism", "nucleotide", "assembly", "start", "stop", "strand"]
        ex1 = full_k[full_k["_k"].isin(vkeys - kkeys)]
        ex2 = full_k[full_k["_k"].isin(kkeys - vkeys)]
        print("\n-- examples: clean drops but v5 kept --")
        print(ex1[cols].head(8).to_string())
        print("\n-- examples: v5 dropped but clean keeps --")
        print(ex2[cols].head(8).to_string())

    if args.out:
        kept.to_parquet(args.out, index=False)
        print("\nwrote", args.out)


if __name__ == "__main__":
    main()
