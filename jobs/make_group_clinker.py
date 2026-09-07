#!/usr/bin/env python3
"""Cut the locus slices clinker compares, one directory per neighbourhood group.

Each variant of a group is represented by one contig, and each contig's GenBank
record is cut to the mcr gene plus FLANK_BP either side. The mcr gene is located
by its coordinates in the CDS table rather than by a protein id, because a CDS
with no protein_id qualifier used to make the first unlabelled gene on the
contig look like the mcr gene and the slice was cut in the wrong place.

  --max-groups N    only the N largest groups (0 = all)
  --max-variants N  at most N variants per group (0 = all); a figure with
                    hundreds of stacked loci cannot be read, and every variant
                    is still counted in the variant map
  --min-variants N  skip groups with fewer than N variants
"""
import argparse
import glob
import os
from collections import defaultdict
from pathlib import Path

import pandas as pd
from Bio import SeqIO

ROOT = Path(os.environ["MCRDB_ROOT"])
ND = ROOT / "data/results/neighborhoods"
CDS = ROOT / "data/assemblies/parsed/cds_features_annotated.parquet"
GB_ROOTS = [ROOT / "data/nuccore/gb", ROOT / "data/nuccore/gb_patch", ROOT / "data/nuccore/gb_coex"]
WINDOW = int(os.environ.get("FLANK_BP", "10000"))


def gbfile(assembly, nuc):
    for root in GB_ROOTS:
        for d in ([assembly] if assembly else []) + ["NO_ASM"]:
            for pat in (f"{nuc}.*.gb", f"{nuc}.gb", f"{nuc}.*.gb.gz", f"{nuc}.gb.gz"):
                hits = glob.glob(str(root / d / pat))
                if hits:
                    return hits[0]
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--max-groups", type=int, default=150)
    ap.add_argument("--max-variants", type=int, default=30)
    ap.add_argument("--min-variants", type=int, default=2)
    args = ap.parse_args()

    vm = pd.read_csv(ND / "neighborhood_variant_map.tsv", sep="\t")
    per_group = vm.groupby("group_id")["variant_idx"].nunique()
    groups = sorted(per_group[per_group >= args.min_variants].index.tolist())
    if args.max_groups:
        groups = [g for g in groups if g < args.max_groups]
    print(f"groups to draw: {len(groups)}", flush=True)
    if not groups:
        return

    mcr = defaultdict(list)
    df = pd.read_parquet(CDS, columns=["nuc_core", "start", "end", "is_mcr_product"])
    for r in df[df["is_mcr_product"] == True].itertuples(index=False):   # noqa: E712
        mcr[r.nuc_core].append((int(r.start), int(r.end)))
    del df

    args.out.mkdir(parents=True, exist_ok=True)
    made = 0
    for gid in groups:
        sub = vm[vm["group_id"] == gid].sort_values("variant_idx")
        picks = sub.groupby("variant_idx").first().reset_index()
        if args.max_variants:
            picks = picks.head(args.max_variants)
        gdir = args.out / f"g{gid}"
        gdir.mkdir(exist_ok=True)
        written = 0
        for row in picks.itertuples(index=False):
            nuc = row.contig
            asm = row.assembly if isinstance(row.assembly, str) else ""
            src = gbfile(asm, nuc)
            anchors = mcr.get(nuc)
            if not src or not anchors:
                continue
            try:
                rec = SeqIO.read(src, "genbank")
            except Exception:                                   # noqa: BLE001
                continue
            s, e = anchors[0]
            piece = rec[max(0, s - WINDOW):min(len(rec), e + WINDOW)]
            tag = f"v{row.variant_idx}_{nuc}"[:16]
            piece.id = piece.name = tag
            piece.description = f"group {gid} variant {row.variant_idx} {nuc}"
            piece.annotations["molecule_type"] = "DNA"
            SeqIO.write(piece, gdir / f"{tag}.gb", "genbank")
            written += 1
        if written < 2:
            for gb in gdir.glob("*.gb"):
                gb.unlink()
            gdir.rmdir()
        else:
            made += 1
    print(f"group directories with at least two slices: {made}", flush=True)


if __name__ == "__main__":
    main()
