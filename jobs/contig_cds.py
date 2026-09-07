#!/usr/bin/env python3
"""Extract every CDS within +/- WINDOW bp of an mcr on each mcr-carrying contig,
with absolute coordinates, so the app's GeneMap can draw the full gene context
(not just the resistance hits). Output is merged into genomes.sqlite and joined
per contig in the contigs API.

Output TSV: nuc_core, assembly, start, end, strand, product, protein_id, is_mcr
"""
import os, sys
from pathlib import Path
import pandas as pd

ROOT = Path(os.environ["MCRDB_ROOT"])
CDS = ROOT / "data" / "assemblies" / "parsed" / "cds_features_annotated.parquet"
OUT = ROOT / "data" / "results" / "neighborhoods" / "contig_cds.tsv"
WINDOW = int(os.environ.get("CDS_WINDOW", "25000"))

df = pd.read_parquet(CDS, columns=["nuc_core", "start", "end", "strand", "product", "protein_id", "is_mcr_product", "assembly"])
mcr_contigs = set(df.loc[df["is_mcr_product"] == True, "nuc_core"])  # noqa: E712
sub = df[df["nuc_core"].isin(mcr_contigs)].copy()
print(f"mcr contigs: {len(mcr_contigs)}   cds on them: {len(sub)}", file=sys.stderr, flush=True)

def norm(p):
    return " ".join(str(p or "").split()) or "hypothetical protein"

rows = []
for nuc, g in sub.groupby("nuc_core"):
    mcrs = g[g["is_mcr_product"] == True]  # noqa: E712
    centers = ((mcrs["start"] + mcrs["end"]) / 2).tolist()
    if not centers:
        continue
    for c in g.itertuples(index=False):
        cc = (c.start + c.end) / 2
        if any(abs(cc - m) <= WINDOW for m in centers):
            rows.append((nuc, c.assembly, int(c.start), int(c.end),
                         1 if c.strand >= 0 else -1,
                         "mcr" if c.is_mcr_product else norm(c.product),
                         str(c.protein_id), 1 if c.is_mcr_product else 0))

out = pd.DataFrame(rows, columns=["nuc_core", "assembly", "start", "end", "strand", "product", "protein_id", "is_mcr"])
out.to_csv(OUT, sep="\t", index=False)
print(f"gene rows: {len(out)}   contigs: {out['nuc_core'].nunique()}   avg/contig: {len(out)/max(1,out['nuc_core'].nunique()):.0f}", file=sys.stderr, flush=True)
