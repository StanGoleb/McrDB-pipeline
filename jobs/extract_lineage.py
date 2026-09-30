#!/usr/bin/env python3
"""Pull the taxonomic identity of every contig out of the GenBank records.

Two fields the deposit already carries and the pipeline never read:

  taxid    the source feature's /db_xref="taxon:N". Unambiguous, and the same
           value the IPG report gives, except that the IPG report frequently
           answers with a higher rank (Gammaproteobacteria where the record
           says Escherichia coli), so the record is the better of the two.

  lineage  the ORGANISM block, which Biopython hands over as
           rec.annotations["taxonomy"]: an ordered list from domain down to
           genus. This is where family, order and class come from; without it
           nothing above genus can be counted, because the genus itself is
           only ever recovered by splitting the organism string.

The names are a snapshot of NCBI's taxonomy as it stood when the records were
fetched. That is a limitation in principle - a family renamed afterwards keeps
its old name here - and not one in practice for this dataset, because every
record came from one fetch campaign: sampling the files finds each order and
family under exactly one spelling.

Writes one row per nucleotide accession.

Stage 06 does this now, as part of the single pass it already makes over these
records, and is the implementation that counts. This script exists for the
databases built before it did: it puts the same two fields on an existing
proteins.sqlite without re-running the pipeline, which is the only reason to
read the records a second time. Once a build has gone through the current
stage 06, nothing here is needed.
"""
import csv
import os
import sys
from datetime import datetime
from pathlib import Path

from Bio import SeqIO

ROOT = Path(os.environ.get("MCRDB_ROOT", "."))
GB_ROOTS = [ROOT / "data/nuccore/gb",
            ROOT / "data/nuccore/gb_coex",
            ROOT / "data/nuccore/gb_patch"]
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "data/assemblies/parsed/lineage.tsv"
# Optional second argument: a file of accessions, one per line. The GenBank tree
# holds every contig of every assembly - 3.3 million files - while the databases
# reference 29,214 of them, so a run that wants only those filters by filename
# and never opens the rest. Without it every record is read.
WANTED = None
if len(sys.argv) > 2:
    WANTED = {ln.strip() for ln in open(sys.argv[2]) if ln.strip()}
    WANTED |= {a.split(".", 1)[0] for a in WANTED}


def log(msg):
    print(f"{datetime.now():[%Y-%m-%d %H:%M:%S]} {msg}", flush=True)


def taxid_of(rec):
    """The source feature's taxon db_xref, as an int, or None."""
    for f in rec.features:
        if f.type != "source":
            continue
        for x in f.qualifiers.get("db_xref", []):
            if str(x).startswith("taxon:"):
                try:
                    return int(str(x).split(":", 1)[1])
                except ValueError:
                    return None
        break
    return None


def main():
    files = []
    for root in GB_ROOTS:
        if not root.exists():
            log(f"[WARN] missing: {root}")
            continue
        for d in sorted(p for p in root.iterdir() if p.is_dir()):
            for f in sorted(d.rglob("*.gb*")):
                if WANTED is not None:
                    stem = f.name.split(".gb")[0]
                    if stem not in WANTED and stem.split(".", 1)[0] not in WANTED:
                        continue
                files.append(f)
    log(f"[INIT] {len(files):,} GenBank files"
        + (f" (filtered to {len(WANTED):,} wanted accessions)" if WANTED else ""))

    OUT.parent.mkdir(parents=True, exist_ok=True)
    seen = set()
    n_rec = n_tax = n_lin = 0
    with open(OUT, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["nucleotide", "taxid", "organism", "lineage"])
        for i, p in enumerate(files, 1):
            if i % 5000 == 0:
                log(f"[INFO] {i:,}/{len(files):,} files, {n_rec:,} records")
            try:
                for rec in SeqIO.parse(p, "genbank"):
                    acc = rec.id
                    if not acc or acc in seen:
                        continue
                    seen.add(acc)
                    tid = taxid_of(rec)
                    lin = rec.annotations.get("taxonomy") or []
                    n_rec += 1
                    n_tax += tid is not None
                    n_lin += bool(lin)
                    w.writerow([acc, tid if tid is not None else "",
                                rec.annotations.get("organism", ""),
                                "; ".join(lin)])
            except Exception as e:                              # noqa: BLE001
                log(f"[WARN] {p.name}: {type(e).__name__}: {e}")

    log(f"[DONE] {n_rec:,} accessions -> {OUT}")
    log(f"[DONE] taxid on {n_tax:,} ({n_tax/max(n_rec,1)*100:.1f}%), "
        f"lineage on {n_lin:,} ({n_lin/max(n_rec,1)*100:.1f}%)")


if __name__ == "__main__":
    main()
