#!/usr/bin/env python3
"""Extract the flanking-protein SEQUENCES (+/- WINDOW bp around each mcr) from the
per-contig GenBank files in data/nuccore/gb (which cover the mcr contigs), so we
can cluster them by SEQUENCE (mmseqs) instead of by product text. This fixes both
the coverage gap (coex FASTA lacked mcr-contig proteins) and the text-vs-sequence
weakness.

Outputs:
  results/neighborhoods/flankseq/flank_proteins.faa   (header = nuc_core|start|end)
  results/neighborhoods/flankseq/flank_meta.tsv        (gene -> product/strand/is_mcr)
"""
import os, sys, glob
from pathlib import Path
import pandas as pd
from Bio import SeqIO

ROOT = Path(os.environ["MGR_ROOT"])
CDS = ROOT / "data" / "assemblies" / "parsed" / "cds_features_annotated_with_asm.parquet"
GBROOTS = [ROOT / "data" / "nuccore" / "gb", ROOT / "data" / "nuccore" / "gb_patch", ROOT / "data" / "nuccore" / "gb_coex"]
OUT = ROOT / "data" / "results" / "neighborhoods" / "flankseq"
OUT.mkdir(parents=True, exist_ok=True)
WINDOW = int(os.environ.get("FLANK_BP", "10000"))

# per mcr contig: assembly + the set of mcr protein_ids (to locate the mcr in gb)
df = pd.read_parquet(CDS, columns=["nuc_core", "protein_id", "is_mcr_product", "assembly_accession"])
mcr = df[df["is_mcr_product"] == True]  # noqa: E712
contig_asm = dict(zip(mcr["nuc_core"], mcr["assembly_accession"]))
# Empty protein ids must not enter this set. A CDS with no protein_id qualifier
# reads as "" below, so an empty id here turns every unlabelled gene on the
# contig into an mcr centre and the window swallows the whole replicon: 26 mcr
# genes lack an id, and the 16 chromosomes they sit on contributed 26,907 of the
# 292,206 flanking genes, 9.2% of the clustering input, as whole-chromosome
# signatures rather than loci.
mcr_pids = (
    mcr.groupby("nuc_core")["protein_id"]
    .apply(lambda s: {str(x) for x in s if str(x) not in ("", "None", "nan")})
    .to_dict()
)
mcr_pids = {k: v for k, v in mcr_pids.items() if v}
print(f"mcr contigs: {len(mcr_pids)}", file=sys.stderr, flush=True)

def gbfile(asm, nuc):
    for gr in GBROOTS:
        hit = glob.glob(str(gr / str(asm) / f"{nuc}.*.gb"))
        if hit:
            return hit[0]
    return None

def norm(p):
    return " ".join(str(p or "").split()) or "hypothetical protein"

n_contig = n_gene = n_missing = 0
faa = open(OUT / "flank_proteins.faa", "w")
meta = open(OUT / "flank_meta.tsv", "w")
meta.write("gene\tnuc_core\tassembly\tstart\tend\tstrand\tproduct\tis_mcr\n")
for nuc, pids in mcr_pids.items():
    asm = contig_asm.get(nuc)
    fp = gbfile(asm, nuc)
    if not fp:
        n_missing += 1
        continue
    try:
        rec = SeqIO.read(fp, "genbank")
    except Exception:
        n_missing += 1
        continue
    cds = [f for f in rec.features if f.type == "CDS"]
    # mcr centres
    centers = []
    for f in cds:
        pid = (f.qualifiers.get("protein_id") or [""])[0]
        if pid and pid in pids:
            centers.append((int(f.location.start) + int(f.location.end)) / 2)
    if not centers:
        n_missing += 1
        continue
    n_contig += 1
    for f in cds:
        s, e = int(f.location.start), int(f.location.end)
        mid = (s + e) / 2
        if not any(abs(mid - c) <= WINDOW for c in centers):
            continue
        tr = (f.qualifiers.get("translation") or [""])[0]
        if not tr:
            continue
        pid = (f.qualifiers.get("protein_id") or [""])[0]
        is_mcr = 1 if pid in pids else 0
        prod = norm((f.qualifiers.get("product") or [""])[0])
        strand = 1 if (f.location.strand or 1) >= 0 else -1
        key = f"{nuc}|{s}|{e}"
        faa.write(f">{key}\n{tr}\n")
        meta.write(f"{key}\t{nuc}\t{asm}\t{s}\t{e}\t{strand}\t{prod}\t{is_mcr}\n")
        n_gene += 1
faa.close(); meta.close()
print(f"contigs done: {n_contig}   genes: {n_gene}   missing gb/mcr: {n_missing}", file=sys.stderr, flush=True)
