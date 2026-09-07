"""Extract the flanking protein sequences around each mcr gene, so the
neighbourhood can be compared by sequence rather than by product text.

The mcr loci come from the deduplicated IPG table, which is the candidate set as
the search defined it and carries the coordinates of each locus. Reading them
from there rather than from a product-text flag is what lets a candidate into the
neighbourhood analysis at all: 2,314 of the records were never called mcr by
their depositor, so a text match never sees them, and stages 23 onward silently
worked on a smaller set than stages 01 to 14.

Using the coordinates also removes the protein-id lookup the previous version
depended on, and with it the failure where an mcr gene with no protein_id turned
every unlabelled gene on the contig into an mcr centre.

Outputs:
  results/neighborhoods/flankseq/flank_proteins.faa   (header = nuc_core|start|end)
  results/neighborhoods/flankseq/flank_meta.tsv       (gene, product, strand, is_mcr)
"""
import glob
import json
import os
import sys
from pathlib import Path

import pandas as pd
from Bio import SeqIO

ROOT = Path(os.environ["MCRDB_ROOT"])
IPG = ROOT / "data" / "ipg" / "dedup" / "ipg_dedup_v5.parquet"
NUC2ASM = ROOT / "data" / "nuccore" / "nuc_core_to_assembly.json"
GBROOTS = [ROOT / "data" / "nuccore" / "gb", ROOT / "data" / "nuccore" / "gb_patch", ROOT / "data" / "nuccore" / "gb_coex"]
OUT = ROOT / "data" / "results" / "neighborhoods" / "flankseq"
OUT.mkdir(parents=True, exist_ok=True)
WINDOW = int(os.environ.get("FLANK_BP", "10000"))


def core(accession):
    """Accession without its version suffix, the form the file names use."""
    return str(accession or "").rsplit(".", 1)[0]


# mcr loci: contig -> [(start, end)], from the candidate set rather than from text
ipg = pd.read_parquet(IPG, columns=["nucleotide", "start", "stop"])
centres = {}
for nuc, s, e in zip(ipg["nucleotide"], ipg["start"], ipg["stop"]):
    c = core(nuc)
    if not c:
        continue
    try:
        lo, hi = int(s), int(e)
    except (TypeError, ValueError):
        continue
    centres.setdefault(c, []).append(((lo + hi) / 2, min(lo, hi), max(lo, hi)))
print(f"mcr loci: {sum(len(v) for v in centres.values()):,} on {len(centres):,} contigs", file=sys.stderr, flush=True)

with open(NUC2ASM) as fh:
    contig_asm = json.load(fh)

# Records with no assembly accession are filed under NO_ASM rather than under a
# GCA_/GCF_ directory, and they are absent from nuc_core_to_assembly.json, so a
# lookup that only consults the map misses all 2,245 of them.
NO_ASM = "NO_ASM"


def gbfile(asm, nuc):
    for dirname in ([str(asm)] if asm else []) + [NO_ASM]:
        for gr in GBROOTS:
            hit = glob.glob(str(gr / dirname / f"{nuc}.*.gb"))
            if hit:
                return hit[0]
    return None

def norm(p):
    return " ".join(str(p or "").split()) or "hypothetical protein"

n_contig = n_missing = 0
faa = open(OUT / "flank_proteins.faa", "w")
meta = open(OUT / "flank_meta.tsv", "w")
meta.write("gene\tnuc_core\tassembly\tstart\tend\tstrand\tproduct\tis_mcr\n")
for nuc, spans in centres.items():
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
    n_contig += 1
    for f in rec.features:
        if f.type != "CDS":
            continue
        s, e = int(f.location.start), int(f.location.end)
        mid = (s + e) / 2
        if not any(abs(mid - c) <= WINDOW for c, _, _ in spans):
            continue
        tr = (f.qualifiers.get("translation") or [""])[0]
        if not tr:
            continue
        # The mcr gene is the one overlapping a locus from the candidate set.
        is_mcr = 1 if any(not (e < lo or s > hi) for _, lo, hi in spans) else 0
        prod = norm((f.qualifiers.get("product") or [""])[0])
        strand = 1 if (f.location.strand or 1) >= 0 else -1
        key = f"{nuc}|{s}|{e}"
        faa.write(f">{key}\n{tr}\n")
        meta.write(f"{key}\t{nuc}\t{asm or ''}\t{s}\t{e}\t{strand}\t{prod}\t{is_mcr}\n")


faa.close()
meta.close()
print(f"contigs written: {n_contig:,}   without a GenBank record: {n_missing:,}", file=sys.stderr)
