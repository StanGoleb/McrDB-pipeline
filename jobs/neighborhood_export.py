#!/usr/bin/env python3
"""Turn the mmseqs neighbourhood clustering into app-ready tables:
 - a stable type_id per locus (ranked by frequency; empty signature = -1),
 - a per-type summary with size, family composition and a human-readable list of
   the most common flank gene products (so a type reads like real genes, not WP_).

Outputs (TSV, copied to the app host and merged into genomes.sqlite):
  neighborhood_assignments.tsv   mcr_pid, nuc_core, assembly, family, type_id
  neighborhood_types_summary.tsv type_id, size, families, top_products, rep_*
"""
import os, json, sys
from pathlib import Path
from collections import Counter
import pandas as pd

ROOT = Path(os.environ["MGR_ROOT"])
ND = ROOT / "data" / "results" / "neighborhoods"
CDS = ROOT / "data" / "assemblies" / "parsed" / "cds_features_annotated_with_asm.parquet"

loci = pd.read_parquet(ND / "mcr_loci_mmseqs.parquet")
print(f"loci: {len(loci)}", file=sys.stderr, flush=True)

cds = pd.read_parquet(CDS, columns=["protein_id", "product"])
prod = dict(zip(cds["protein_id"].astype(str), cds["product"].astype(str)))
del cds
print(f"product map: {len(prod)}", file=sys.stderr, flush=True)

sizes = loci[loci["setsig"] != ""].groupby("setsig").size().sort_values(ascending=False)
type_of = {sig: i for i, sig in enumerate(sizes.index)}  # frequency rank, 0-based
loci["type_id"] = loci["setsig"].map(lambda s: type_of.get(s, -1) if s else -1)

rows = []
for sig, grp in loci[loci["type_id"] >= 0].groupby("setsig"):
    c = Counter()
    for fl in grp["flanks"]:
        if not fl:
            continue
        for tk in fl.split(";"):
            pid = tk.split(":", 1)[1]
            p = " ".join(str(prod.get(pid, "")).strip().lower().split())
            if p and p != "hypothetical protein":
                c[p] += 1
    rep = grp.iloc[0]
    rows.append({
        "type_id": type_of[sig],
        "size": len(grp),
        "families": json.dumps(grp["family"].value_counts().to_dict()),
        "top_products": " | ".join(p for p, _ in c.most_common(6)),
        "rep_assembly": rep["assembly"],
        "rep_contig": rep["nuc_core"],
    })
types = pd.DataFrame(rows).sort_values("type_id")

loci[["mcr_pid", "nuc_core", "assembly", "family", "type_id"]].to_csv(
    ND / "neighborhood_assignments.tsv", sep="\t", index=False)
types.to_csv(ND / "neighborhood_types_summary.tsv", sep="\t", index=False)

n_class = int((loci["type_id"] >= 0).sum())
print(f"types: {len(types)}   classified loci: {n_class}/{len(loci)} ({100*n_class/len(loci):.1f}%)", file=sys.stderr, flush=True)
print("top 8 types:", file=sys.stderr)
for t in types.head(8).itertuples(index=False):
    print(f"  type {t.type_id:3d}  n={t.size:5d}  {t.top_products[:80]}", file=sys.stderr, flush=True)
