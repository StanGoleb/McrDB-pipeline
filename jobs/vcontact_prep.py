#!/usr/bin/env python3
"""Prepare vConTACT2 input for the mcr-carrying virus contigs: subset the geNomad
virus proteins to those contigs and write the gene-to-genome mapping.

Inputs : data/results/neighborhoods/mcr_virus_contigs.txt  (one contig id per line)
         data/results/genomad/nuccore_contigs_summary/nuccore_contigs_virus_proteins.faa
Outputs: data/results/vcontact/mcr_virus_proteins.faa
         data/results/vcontact/gene2genome.csv
"""
import os, csv, sys
from pathlib import Path

ROOT = Path(os.environ["MCRDB_ROOT"])
CONTIGS = ROOT / "data" / "results" / "neighborhoods" / "mcr_virus_contigs.txt"
FAA = ROOT / "data" / "results" / "genomad" / "nuccore_contigs_summary" / "nuccore_contigs_virus_proteins.faa"
OUT = ROOT / "data" / "results" / "vcontact"
OUT.mkdir(parents=True, exist_ok=True)

def bare(acc):
    """Accession without its version suffix.

    The contig list and the geNomad protein file do not always carry the same
    version of the same record, and matching the two verbatim silently dropped
    41 of 259 contigs - they were present all along, filed as .1 against .2.
    """
    return acc.rsplit(".", 1)[0] if "." in acc else acc

wanted_raw = {ln.strip() for ln in open(CONTIGS) if ln.strip()}
wanted = {bare(a) for a in wanted_raw}
print(f"mcr-virus contigs: {len(wanted_raw)} ({len(wanted)} distinct accessions)",
      file=sys.stderr, flush=True)

kept = 0
keep = False
rows = []
with open(FAA) as fh, open(OUT / "mcr_virus_proteins.faa", "w") as out:
    for line in fh:
        if line.startswith(">"):
            pid = line[1:].split()[0]              # e.g. DAOJNX010000182.1_1
            contig = bare(pid.rsplit("_", 1)[0])   # e.g. DAOJNX010000182
            keep = contig in wanted
            if keep:
                out.write(">" + pid + "\n")        # drop the prodigal comment
                rows.append((pid, contig, "None"))
                kept += 1
        elif keep:
            out.write(line)

with open(OUT / "gene2genome.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["protein_id", "contig_id", "keywords"])
    w.writerows(rows)

genomes = len({c for _, c, _ in rows})
print(f"proteins kept: {kept}   genomes: {genomes}", file=sys.stderr, flush=True)
