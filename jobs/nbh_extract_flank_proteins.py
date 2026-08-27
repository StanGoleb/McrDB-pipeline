#!/usr/bin/env python3
"""Step 1 of the mmseqs neighbourhood clustering: for every mcr locus collect the
flanking CDS within +/- FLANK bp, record their protein ids (oriented so the mcr
points forward), and extract just those protein sequences from the full coex
protein FASTA. The extracted set is then clustered by sequence (step 2) so that
flank genes are grouped as orthologues rather than by free-text product.

Outputs: data/results/neighborhoods/loci_flanks.parquet
         data/results/neighborhoods/flank_proteins.faa
"""
import os, re, sys
from pathlib import Path
import pandas as pd

ROOT = Path(os.environ["MGR_ROOT"])
CDS = ROOT / "data" / "assemblies" / "parsed" / "cds_features_annotated_with_asm.parquet"
FAA = ROOT / "data" / "assemblies" / "parsed_coex" / "nuccore_proteins.faa"
OUT = ROOT / "data" / "results" / "neighborhoods"
OUT.mkdir(parents=True, exist_ok=True)
FLANK = int(os.environ.get("FLANK_BP", "10000"))


def fam(gene, product):
    m = re.search(r"mcr[-_ ]?(\d+)", f"{gene} {product}".lower())
    return f"mcr-{m.group(1)}" if m else "mcr"


def main():
    df = pd.read_parquet(CDS, columns=["nuc_core", "start", "end", "strand", "product",
                                       "gene", "protein_id", "is_mcr_product", "assembly_accession"])
    mcr = df[df["is_mcr_product"] == True]  # noqa: E712
    print(f"mcr loci: {len(mcr)}", file=sys.stderr, flush=True)
    mcr_contigs = set(mcr["nuc_core"])
    sub = df[df["nuc_core"].isin(mcr_contigs)]
    by = {k: g.sort_values("start").reset_index(drop=True) for k, g in sub.groupby("nuc_core")}

    rows, needed = [], set()
    for m in mcr.itertuples(index=False):
        g = by.get(m.nuc_core)
        if g is None:
            continue
        mstr = 1 if m.strand >= 0 else -1
        center = (m.start + m.end) // 2
        win = g[(g["end"] >= m.start - FLANK) & (g["start"] <= m.end + FLANK)]
        fl = []
        for c in win.itertuples(index=False):
            if c.protein_id == m.protein_id and c.start == m.start:
                continue
            pid = str(c.protein_id) if c.protein_id else ""
            if not pid:
                continue
            cc = (c.start + c.end) // 2
            rel = (cc - center) * mstr
            fl.append((rel, pid))
            needed.add(pid)
        fl.sort()
        rows.append({
            "mcr_pid": m.protein_id, "nuc_core": m.nuc_core, "assembly": m.assembly_accession,
            "family": fam(m.gene, m.product),
            "flanks": ";".join((("u" if r < 0 else "d") + ":" + p) for r, p in fl),
        })
    pd.DataFrame(rows).to_parquet(OUT / "loci_flanks.parquet", index=False)
    print(f"loci written: {len(rows)}   distinct flank proteins needed: {len(needed)}", file=sys.stderr, flush=True)

    # Stream the 38 GB FASTA, keep only needed proteins (match leading id token).
    kept = 0
    keep = False
    with open(FAA) as fh, open(OUT / "flank_proteins.faa", "w") as out:
        for line in fh:
            if line.startswith(">"):
                pid = line[1:].split("|", 1)[0].strip()
                keep = pid in needed
                if keep:
                    out.write(line)
                    kept += 1
            elif keep:
                out.write(line)
    print(f"flank protein sequences written: {kept} / {len(needed)}", file=sys.stderr, flush=True)


if __name__ == "__main__":
    main()
