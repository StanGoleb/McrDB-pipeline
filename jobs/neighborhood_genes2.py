#!/usr/bin/env python3
"""Precompute a to-scale flank layout per member contig of each recurring
neighbourhood type, so the app can draw a clinker-style figure: genes as arrows
at their real bp offset from the mcr (oriented so the mcr points right), coloured
by orthologue cluster.

Output TSV columns: type_id, contig, assembly, rel_start, rel_end, strand,
  cluster, product, is_mcr   (rel_* in bp relative to the mcr centre, oriented)
"""
import os, sys
from pathlib import Path
import pandas as pd

ROOT = Path(os.environ["MGR_ROOT"])
ND = ROOT / "data" / "results" / "neighborhoods"
CDS = ROOT / "data" / "assemblies" / "parsed" / "cds_features_annotated_with_asm.parquet"
FLANK = 5000
CAP = 20  # member contigs drawn per group

loci = pd.read_parquet(ND / "mcr_loci_mmseqs.parquet")
asg = pd.read_csv(ND / "neighborhood_assignments.tsv", sep="\t")
loci = loci.merge(asg[["mcr_pid", "nuc_core", "assembly", "type_id"]],
                  on=["mcr_pid", "nuc_core", "assembly"], how="left")
loci = loci[loci["type_id"] >= 0]
sizes = loci.groupby("type_id").size()
recurring = set(sizes[sizes >= 2].index)
sel = loci[loci["type_id"].isin(recurring)].groupby("type_id").head(CAP)
print(f"recurring groups: {len(recurring)}   selected loci: {len(sel)}", file=sys.stderr, flush=True)

rep = {}
with open(ND / "clust_cluster.tsv") as fh:
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) == 2:
            rep[p[1].split("|", 1)[0]] = p[0].split("|", 1)[0]

wanted_contigs = set(sel["nuc_core"])
cds = pd.read_parquet(CDS, columns=["nuc_core", "start", "end", "strand", "product", "protein_id", "is_mcr_product"])
cds = cds[cds["nuc_core"].isin(wanted_contigs)]
by = {k: g for k, g in cds.groupby("nuc_core")}
print(f"cds on selected contigs: {len(cds)}", file=sys.stderr, flush=True)

def norm(p):
    return " ".join(str(p or "").split()) or "hypothetical protein"

rows = []
# a locus is identified by (type_id, nuc_core, assembly, mcr_pid)
for m in sel.itertuples(index=False):
    g = by.get(m.nuc_core)
    if g is None:
        continue
    # locate the mcr CDS for this locus
    mrow = g[(g["protein_id"] == m.mcr_pid)]
    if len(mrow) == 0:
        continue
    mr = mrow.iloc[0]
    mstr = 1 if mr["strand"] >= 0 else -1
    center = (mr["start"] + mr["end"]) / 2
    win = g[(g["end"] >= mr["start"] - FLANK) & (g["start"] <= mr["end"] + FLANK)]
    for c in win.itertuples(index=False):
        rs = (c.start - center) * mstr
        re = (c.end - center) * mstr
        lo, hi = (rs, re) if rs <= re else (re, rs)
        is_mcr = 1 if (c.protein_id == m.mcr_pid) else 0
        rstr = (1 if c.strand >= 0 else -1) * mstr
        cluster = "MCR" if is_mcr else rep.get(c.protein_id, c.protein_id)
        product = "mcr" if is_mcr else norm(c.product)
        rows.append((int(m.type_id), m.nuc_core, m.assembly, int(round(lo)), int(round(hi)), rstr, cluster, product, is_mcr))

out = pd.DataFrame(rows, columns=["type_id", "contig", "assembly", "rel_start", "rel_end", "strand", "cluster", "product", "is_mcr"])
out.to_csv(ND / "neighborhood_genes.tsv", sep="\t", index=False)
print(f"gene rows: {len(out)}   groups: {out['type_id'].nunique()}   contigs: {out['contig'].nunique()}", file=sys.stderr, flush=True)
