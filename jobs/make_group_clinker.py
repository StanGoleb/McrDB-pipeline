#!/usr/bin/env python3
"""For the top-N similarity groups, slice each representative contig's GenBank to
the mcr +/- WINDOW region, so the wrapper can run the real clinker per group.
Representatives span a group's distinct variants, so clinker shows the shared
core and the cross-variant differences with its own sequence alignment.

Input : data/results/neighborhoods/neighborhood_group_reps.tsv (group_id, contig, assembly, variant_size)
Output: data/results/clinker_groups/g<id>/<contig>.gb
"""
import os, sys, glob
from pathlib import Path
import pandas as pd
from Bio import SeqIO

ROOT = Path(os.environ["MCRDB_ROOT"])
REPS = ROOT / "data" / "results" / "neighborhoods" / "neighborhood_group_reps.tsv"
CDS = ROOT / "data" / "assemblies" / "parsed" / "cds_features_annotated_with_asm.parquet"
GBROOTS = [ROOT / "data" / "nuccore" / "gb", ROOT / "data" / "nuccore" / "gb_patch", ROOT / "data" / "nuccore" / "gb_coex"]
OUT = ROOT / "data" / "results" / "clinker_groups"
WINDOW = int(os.environ.get("FLANK_BP", "10000"))
TOP = int(os.environ.get("CLINKER_TOP_GROUPS", "150"))

reps = pd.read_csv(REPS, sep="\t")
reps = reps[reps["group_id"] < TOP]
# only groups with >=2 representatives are worth a comparison
counts = reps.groupby("group_id").size()
keep = set(counts[counts >= 2].index)
reps = reps[reps["group_id"].isin(keep)]
print(f"groups to draw: {reps['group_id'].nunique()}   rep contigs: {len(reps)}", file=sys.stderr, flush=True)

# mcr protein_ids per contig (to locate the mcr in the GenBank)
df = pd.read_parquet(CDS, columns=["nuc_core", "protein_id", "is_mcr_product"])
mcr = df[df["is_mcr_product"] == True]  # noqa: E712
# Empty ids must not enter this set: a CDS with no protein_id qualifier reads
# as "" below, so an empty id here makes the first unlabelled gene on the
# contig look like the mcr gene and the slice is cut in the wrong place.
mcr_pids = (
    mcr.groupby("nuc_core")["protein_id"]
    .apply(lambda s: {str(x) for x in s if str(x) not in ("", "None", "nan")})
    .to_dict()
)
mcr_pids = {k: v for k, v in mcr_pids.items() if v}

def gbfile(asm, nuc):
    for gr in GBROOTS:
        hit = glob.glob(str(gr / str(asm) / f"{nuc}.*.gb"))
        if hit:
            return hit[0]
    return None

if OUT.exists():
    import shutil
    shutil.rmtree(OUT)
OUT.mkdir(parents=True, exist_ok=True)

made = 0
for gid, grp in reps.groupby("group_id"):
    gdir = OUT / f"g{gid}"
    gdir.mkdir(exist_ok=True)
    n = 0
    for r in grp.itertuples(index=False):
        pids = mcr_pids.get(r.contig)
        if not pids:
            continue
        fp = gbfile(r.assembly, r.contig)
        if not fp:
            continue
        try:
            rec = SeqIO.read(fp, "genbank")
        except Exception:
            continue
        feat = None
        for f in rec.features:
            pid_of = (f.qualifiers.get("protein_id") or [""])[0]
            if f.type == "CDS" and pid_of and pid_of in pids:
                feat = f
                break
        if feat is None:
            continue
        s, e = int(feat.location.start), int(feat.location.end)
        lo, hi = max(0, s - WINDOW), min(len(rec), e + WINDOW)
        sub = rec[lo:hi]
        tag = f"{r.contig}_n{r.variant_size}"
        sub.id = tag[:16]; sub.name = tag[:16]
        sub.description = f"variant n={r.variant_size}"
        sub.annotations["molecule_type"] = "DNA"
        SeqIO.write(sub, gdir / f"{tag}.gb", "genbank")
        n += 1
    if n < 2:
        # not enough to compare; drop
        for gb in gdir.glob("*.gb"):
            gb.unlink()
        gdir.rmdir()
    else:
        made += 1
print(f"group dirs with >=2 slices: {made}", file=sys.stderr, flush=True)
