"""Uncapped clinker figures for the groups the standard run truncates.

Stage 24 draws at most REPS_PER_GROUP variants per group, which keeps the usual
figure readable. Twenty groups hold more than that - the largest 317 variants -
so for those the standard figure shows a sample. This renders them in full.

The figures are large by construction. That is the point: the count reported in
the text is over every variant, and this is what every variant looks like.

Input : data/results/neighborhoods/neighborhood_variant_map.tsv
Output: data/results/clinker_groups_full/g<id>/<contig>.gb
"""
import glob
import os
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd
from Bio import SeqIO

ROOT = Path(os.environ["MGR_ROOT"])
ND = ROOT / "data/results/neighborhoods"
CDS = ROOT / "data/assemblies/parsed/cds_features_annotated_with_asm.parquet"
GBROOTS = [ROOT / "data/nuccore/gb", ROOT / "data/nuccore/gb_patch", ROOT / "data/nuccore/gb_coex"]
OUT = ROOT / "data/results/clinker_groups_full"
WINDOW = int(os.environ.get("CLINKER_WINDOW", "7000"))
MIN_VARIANTS = int(os.environ.get("FULL_MIN_VARIANTS", "31"))


def gbfile(assembly, nuc):
    for root in GBROOTS:
        for d in ([assembly] if assembly else []) + ["NO_ASM"]:
            for pat in (f"{nuc}.*.gb", f"{nuc}.gb"):
                hits = glob.glob(str(root / d / pat))
                if hits:
                    return hits[0]
    return None


def main():
    vm = pd.read_csv(ND / "neighborhood_variant_map.tsv", sep="\t")
    per_group = vm.groupby("group_id")["variant_idx"].nunique()
    big = sorted(per_group[per_group >= MIN_VARIANTS].index.tolist())
    print(f"[full] {len(big)} groups with >= {MIN_VARIANTS} variants: {big}", flush=True)
    if not big:
        return

    mcr = defaultdict(list)
    df = pd.read_parquet(CDS, columns=["nuc_core", "start", "end", "is_mcr_product", "protein_id"])
    for r in df[df["is_mcr_product"] == True].itertuples(index=False):  # noqa: E712
        mcr[r.nuc_core].append((int(r.start), int(r.end)))
    del df

    OUT.mkdir(parents=True, exist_ok=True)
    for gid in big:
        sub = vm[vm["group_id"] == gid]
        # one contig per variant, the first listed
        picks = sub.sort_values("variant_idx").groupby("variant_idx").first().reset_index()
        gdir = OUT / f"g{gid}"
        gdir.mkdir(exist_ok=True)
        written = 0
        for row in picks.itertuples(index=False):
            nuc, asm = row.contig, (row.assembly if isinstance(row.assembly, str) else "")
            src = gbfile(asm, nuc)
            anchors = mcr.get(nuc)
            if not src or not anchors:
                continue
            try:
                rec = SeqIO.read(src, "genbank")
            except Exception:
                continue
            s, e = anchors[0]
            lo, hi = max(0, s - WINDOW), min(len(rec), e + WINDOW)
            piece = rec[lo:hi]
            tag = f"v{row.variant_idx}_{nuc}"[:16]
            piece.id = tag
            piece.name = tag
            piece.description = f"group {gid} variant {row.variant_idx} {nuc}"
            SeqIO.write(piece, gdir / f"{tag}.gb", "genbank")
            written += 1
        print(f"[full] group {gid}: {written} of {len(picks)} variants sliced", flush=True)


if __name__ == "__main__":
    main()
