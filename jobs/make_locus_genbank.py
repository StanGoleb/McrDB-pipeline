#!/usr/bin/env python3
"""Stage 2a of clinker: for the top-N neighbourhood types, pick one representative
mcr locus per type and slice its contig GenBank to the mcr +/- WINDOW region, so
clinker can compare the distinct mcr genomic contexts side by side.

Inputs : data/results/neighborhoods/mcr_loci_mmseqs.parquet
         data/nuccore/gb_coex/<assembly>/<contig>.gb
Outputs: data/results/neighborhoods/clinker_gb/type<NN>_<family>_<assembly>.gb
"""
import os, sys, glob
from pathlib import Path
import pandas as pd
from Bio import SeqIO

ROOT = Path(os.environ["MGR_ROOT"])
ND = ROOT / "data" / "results" / "neighborhoods"
# mcr contigs live under gb/; gb_coex/ holds the co-existing contigs; gb_patch/
# is a fill-in set. Search all three.
GBROOTS = [ROOT / "data" / "nuccore" / "gb",
           ROOT / "data" / "nuccore" / "gb_coex",
           ROOT / "data" / "nuccore" / "gb_patch"]
OUTDIR = ND / "clinker_gb"
WINDOW = int(os.environ.get("FLANK_BP", "10000"))
TOP = int(os.environ.get("CLINKER_TOP", "18"))


def main():
    loci = pd.read_parquet(ND / "mcr_loci_mmseqs.parquet")
    # rank neighbourhood types by size, drop the empty-signature bucket.
    sizes = loci[loci["setsig"] != ""].groupby("setsig").size().sort_values(ascending=False)
    top_sigs = list(sizes.head(TOP).index)
    print(f"top types selected: {len(top_sigs)}", file=sys.stderr, flush=True)

    if OUTDIR.exists():
        for f in OUTDIR.glob("*.gb"):
            f.unlink()
    OUTDIR.mkdir(parents=True, exist_ok=True)

    written = 0
    for rank, sig in enumerate(top_sigs):
        members = loci[loci["setsig"] == sig]
        picked = False
        for m in members.itertuples(index=False):
            if not m.assembly or str(m.assembly) == "None":
                continue
            gbs = []
            for gr in GBROOTS:
                gbs = sorted(glob.glob(str(gr / str(m.assembly) / f"{m.nuc_core}.*.gb")))
                if gbs:
                    break
            if not gbs:
                continue
            try:
                rec = SeqIO.read(gbs[0], "genbank")
            except Exception as e:
                print(f"  read fail {gbs[0]}: {e}", file=sys.stderr)
                continue
            feat = None
            for f in rec.features:
                if f.type == "CDS" and m.mcr_pid in f.qualifiers.get("protein_id", []):
                    feat = f
                    break
            if feat is None:
                continue
            s, e = int(feat.location.start), int(feat.location.end)
            lo, hi = max(0, s - WINDOW), min(len(rec), e + WINDOW)
            sub = rec[lo:hi]
            tag = f"type{rank:02d}_{m.family}_{m.assembly}"
            sub.id = tag[:16]
            sub.name = tag[:16]
            sub.description = f"{m.family} neighbourhood type {rank} (n={len(members)}) {m.nuc_core}"
            sub.annotations["molecule_type"] = "DNA"
            SeqIO.write(sub, OUTDIR / f"{tag}.gb", "genbank")
            written += 1
            picked = True
            print(f"  type{rank:02d} n={len(members):5d} {m.family:7s} {m.assembly} {m.nuc_core}", file=sys.stderr, flush=True)
            break
        if not picked:
            print(f"  type{rank:02d} n={len(members):5d} : no representative with a GenBank + mcr feature", file=sys.stderr)

    print(f"\nGenBank loci written: {written} -> {OUTDIR}", file=sys.stderr, flush=True)


if __name__ == "__main__":
    main()
