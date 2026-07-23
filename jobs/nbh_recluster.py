#!/usr/bin/env python3
"""Step 3 of the mmseqs neighbourhood clustering: turn each mcr locus into a
signature over flank-protein ORTHOLOGUE clusters (from mmseqs, step 2) instead of
free-text products, then group loci that share the same flank orthologue content.

Inputs : data/results/neighborhoods/loci_flanks.parquet
         data/results/neighborhoods/clust_cluster.tsv   (mmseqs easy-cluster)
Outputs: data/results/neighborhoods/mcr_loci_mmseqs.parquet
         data/results/neighborhoods/neighborhood_types_mmseqs.csv
"""
import os, sys
from pathlib import Path
import pandas as pd

ROOT = Path(os.environ["MGR_ROOT"])
OUT = ROOT / "data" / "results" / "neighborhoods"


def main():
    loci = pd.read_parquet(OUT / "loci_flanks.parquet")

    # protein id -> cluster representative id (both reduced to leading token).
    rep = {}
    with open(OUT / "clust_cluster.tsv") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) != 2:
                continue
            r, mem = parts
            rep[mem.split("|", 1)[0]] = r.split("|", 1)[0]
    print(f"clustered flank proteins: {len(rep)}", file=sys.stderr, flush=True)

    def sig(flanks):
        if not flanks:
            return ""
        toks = set()
        for tk in flanks.split(";"):
            _, pid = tk.split(":", 1)
            toks.add(rep.get(pid, pid))  # fallback: singleton = its own id
        return "|".join(sorted(toks))

    loci["setsig"] = loci["flanks"].map(sig)
    loci.to_parquet(OUT / "mcr_loci_mmseqs.parquet", index=False)

    types = loci.groupby("setsig").agg(
        size=("mcr_pid", "size"),
        families=("family", lambda s: ",".join(sorted(set(s)))),
        rep_nuc_core=("nuc_core", "first"),
        rep_assembly=("assembly", "first"),
    ).sort_values("size", ascending=False).reset_index()
    types.insert(0, "type_id", range(len(types)))
    types["n_clusters"] = types["setsig"].map(lambda s: 0 if not s else len(s.split("|")))
    types.to_csv(OUT / "neighborhood_types_mmseqs.csv", index=False)

    singl = int((types["size"] == 1).sum())
    big = int(types[types["size"] >= 5]["size"].sum())
    print(f"\nloci: {len(loci)}   neighbourhood types (mmseqs): {len(types)}  (singletons: {singl})", file=sys.stderr, flush=True)
    print(f"loci in recurring types (size>=5): {big} / {len(loci)} ({100*big/max(1,len(loci)):.1f}%)", file=sys.stderr, flush=True)
    print("top-20 types (size | n_flank_clusters | families | representative):", file=sys.stderr, flush=True)
    for t in types.head(20).itertuples(index=False):
        print(f"  {t.size:5d} | {t.n_clusters:2d} clusters | {t.families:18s} | {t.rep_assembly} {t.rep_nuc_core}", file=sys.stderr, flush=True)


if __name__ == "__main__":
    main()
