#!/usr/bin/env python3
"""Precompute, for each recurring neighbourhood type, the flanking-gene layout of
its member contigs so the app can draw a clinker-style synteny comparison from our
own data: mcr in the centre, flanking genes ordered upstream/downstream, coloured
by their orthologue cluster (mmseqs) so shared genes line up across contigs.

Outputs: data/results/neighborhoods/neighborhood_genes.tsv
  columns: type_id, contig, assembly, slot, cluster, product, is_mcr
  slot 0 = the mcr; negative = upstream, positive = downstream (mcr-oriented).
"""
import os, sys
from pathlib import Path
import pandas as pd

ROOT = Path(os.environ["MGR_ROOT"])
ND = ROOT / "data" / "results" / "neighborhoods"
CDS = ROOT / "data" / "assemblies" / "parsed" / "cds_features_annotated_with_asm.parquet"
CAP = 25  # member contigs drawn per group

loci = pd.read_parquet(ND / "mcr_loci_mmseqs.parquet")
asg = pd.read_csv(ND / "neighborhood_assignments.tsv", sep="\t")
loci = loci.merge(asg[["mcr_pid", "nuc_core", "assembly", "type_id"]],
                  on=["mcr_pid", "nuc_core", "assembly"], how="left")
loci = loci[loci["type_id"] >= 0]

sizes = loci.groupby("type_id").size()
recurring = set(sizes[sizes >= 2].index)
print(f"recurring groups: {len(recurring)}", file=sys.stderr, flush=True)

rep = {}
with open(ND / "clust_cluster.tsv") as fh:
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) == 2:
            rep[p[1].split("|", 1)[0]] = p[0].split("|", 1)[0]

cds = pd.read_parquet(CDS, columns=["protein_id", "product"])
prod = dict(zip(cds["protein_id"].astype(str), cds["product"].astype(str)))
del cds
print(f"product map: {len(prod)}", file=sys.stderr, flush=True)

rows = []
for tid, grp in loci[loci["type_id"].isin(recurring)].groupby("type_id"):
    for m in grp.head(CAP).itertuples(index=False):
        rows.append((int(tid), m.nuc_core, m.assembly, 0, "MCR", "mcr", 1))
        if not m.flanks:
            continue
        toks = m.flanks.split(";")
        up = [t for t in toks if t.startswith("u:")]
        dn = [t for t in toks if t.startswith("d:")]
        for i, t in enumerate(up):
            pid = t.split(":", 1)[1]
            slot = -(len(up) - i)
            p = " ".join(str(prod.get(pid, "")).split()) or "hypothetical protein"
            rows.append((int(tid), m.nuc_core, m.assembly, slot, rep.get(pid, pid), p, 0))
        for i, t in enumerate(dn):
            pid = t.split(":", 1)[1]
            p = " ".join(str(prod.get(pid, "")).split()) or "hypothetical protein"
            rows.append((int(tid), m.nuc_core, m.assembly, i + 1, rep.get(pid, pid), p, 0))

out = pd.DataFrame(rows, columns=["type_id", "contig", "assembly", "slot", "cluster", "product", "is_mcr"])
out.to_csv(ND / "neighborhood_genes.tsv", sep="\t", index=False)
print(f"gene rows: {len(out)}   groups: {out['type_id'].nunique()}   contigs: {out['contig'].nunique()}", file=sys.stderr, flush=True)
