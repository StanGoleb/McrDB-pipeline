#!/usr/bin/env python3
"""Cluster the genomic neighbourhoods of every mcr locus so that clinker has a
small, non-redundant set of representatives to compare, instead of tens of
thousands of loci.

For each mcr CDS the flanking CDS within +/- FLANK bp are read, oriented so the
mcr points forward, and reduced to a signature of their product annotations.
Loci that share the same flank gene content form a neighbourhood type; the
largest types are what is worth drawing with clinker.

Inputs : data/assemblies/parsed/cds_features_annotated_with_asm.parquet
Outputs: data/results/neighborhoods/mcr_loci.parquet       (per-locus signature + type)
         data/results/neighborhoods/neighborhood_types.csv (type, size, representative)
"""
import os, sys
from pathlib import Path
import pandas as pd

ROOT = Path(os.environ["MGR_ROOT"])
CDS = ROOT / "data" / "assemblies" / "parsed" / "cds_features_annotated_with_asm.parquet"
OUTDIR = ROOT / "data" / "results" / "neighborhoods"
OUTDIR.mkdir(parents=True, exist_ok=True)
FLANK = int(os.environ.get("FLANK_BP", "10000"))


def norm(p):
    p = (str(p) if p is not None else "").strip().lower()
    return " ".join(p.split()) if p else "hypothetical protein"


def mcr_family(gene, prod):
    import re
    m = re.search(r"mcr[-_ ]?(\d+)", f"{gene} {prod}".lower())
    return f"mcr-{m.group(1)}" if m else "mcr"


def main():
    df = pd.read_parquet(
        CDS,
        columns=["nuc_core", "start", "end", "strand", "product", "gene",
                 "protein_id", "is_mcr_product", "assembly_accession"],
    )
    df["prod"] = df["product"].map(norm)
    mcr = df[df["is_mcr_product"] == True]  # noqa: E712
    print(f"mcr loci: {len(mcr)}", file=sys.stderr)

    # Restrict the CDS table to contigs that carry an mcr, then index per contig.
    mcr_contigs = set(mcr["nuc_core"])
    sub = df[df["nuc_core"].isin(mcr_contigs)]
    by_contig = {k: g.sort_values("start").reset_index(drop=True) for k, g in sub.groupby("nuc_core")}
    print(f"contigs with mcr: {len(by_contig)}  cds on them: {len(sub)}", file=sys.stderr)

    rows = []
    for m in mcr.itertuples(index=False):
        g = by_contig.get(m.nuc_core)
        if g is None:
            continue
        mstr = 1 if m.strand >= 0 else -1
        center = (m.start + m.end) // 2
        win = g[(g["end"] >= m.start - FLANK) & (g["start"] <= m.end + FLANK)]
        flanks = []
        for c in win.itertuples(index=False):
            if c.protein_id == m.protein_id and c.start == m.start:
                continue
            tok = "mcr" if c.is_mcr_product else c.prod
            cc = (c.start + c.end) // 2
            rel = (cc - center) * mstr  # oriented distance from mcr
            flanks.append((rel, tok))
        flanks.sort()
        ordered = ">".join((("u:" if r < 0 else "d:") + t) for r, t in flanks)  # upstream/downstream oriented
        informative = sorted({t for _, t in flanks if t not in ("hypothetical protein",)})
        setsig = "|".join(informative)
        rows.append({
            "nuc_core": m.nuc_core,
            "assembly": m.assembly_accession,
            "protein_id": m.protein_id,
            "family": mcr_family(m.gene, m.prod),
            "n_flank": len(flanks),
            "setsig": setsig,
            "ordered": ordered,
        })

    res = pd.DataFrame(rows)
    res.to_parquet(OUTDIR / "mcr_loci.parquet", index=False)

    # Neighbourhood types = identical informative flank gene content.
    grp = res.groupby("setsig")
    types = grp.agg(
        size=("protein_id", "size"),
        families=("family", lambda s: ",".join(sorted(set(s)))),
        rep_nuc_core=("nuc_core", "first"),
        rep_assembly=("assembly", "first"),
        rep_ordered=("ordered", "first"),
    ).sort_values("size", ascending=False).reset_index()
    types.insert(0, "type_id", range(len(types)))
    types.to_csv(OUTDIR / "neighborhood_types.csv", index=False)

    n_singleton = int((types["size"] == 1).sum())
    print(f"\nloci clustered: {len(res)}", file=sys.stderr)
    print(f"neighbourhood types: {len(types)}  (singletons: {n_singleton})", file=sys.stderr)
    print(f"top-20 types (size | families | representative | flank content):", file=sys.stderr)
    for t in types.head(20).itertuples(index=False):
        content = t.setsig[:90] + ("..." if len(t.setsig) > 90 else "")
        print(f"  {t.size:5d} | {t.families:16s} | {t.rep_assembly} {t.rep_nuc_core} | {content}", file=sys.stderr)
    # coverage: how many loci sit in a type of size >= 5
    big = types[types["size"] >= 5]["size"].sum()
    print(f"\nloci in recurring types (size>=5): {big} / {len(res)} ({100*big/max(1,len(res)):.1f}%)", file=sys.stderr)


if __name__ == "__main__":
    main()
