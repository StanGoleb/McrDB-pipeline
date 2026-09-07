#!/usr/bin/env python3
"""Read every fetched GenBank record once.

Both trees are read here: data/nuccore/gb holds the contigs that carry an mcr
gene, data/nuccore/gb_coex the other contigs of the same assemblies, and
gb_patch what a re-fetch filled in. A contig is called an mcr contig when the
deduplicated set puts an mcr gene on it, not because of which directory its
record happens to sit in.

Outputs, all under data/assemblies/parsed:
  nuccore_meta.parquet     one row per contig: length, organism, assembly, class
  cds_features.parquet     every CDS with its coordinates and product
  nuccore_proteins.faa     the CDS translations the annotation stages search
  nuccore_contigs.fna      the sequences of the mcr contigs, for the contig-level
                           tools; the rest would add terabases nothing reads
"""
import gzip
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Seq import UndefinedSequenceError

ROOT = Path(os.environ["MCRDB_ROOT"])
GB_ROOTS = [ROOT / "data/nuccore/gb", ROOT / "data/nuccore/gb_coex", ROOT / "data/nuccore/gb_patch"]
IPG = ROOT / "data/ipg/dedup/ipg_dedup.parquet"
OUT_DIR = ROOT / "data/assemblies/parsed"
LOG = ROOT / "logs/parse_nuccore.log"
THREADS = int(os.environ.get("SLURM_CPUS_PER_TASK") or os.environ.get("SLURM_NTASKS") or 8)


def log(msg):
    line = f"{datetime.now():[%Y-%m-%d %H:%M:%S]} {msg}"
    print(line, flush=True)
    LOG.parent.mkdir(parents=True, exist_ok=True)
    with open(LOG, "a") as fh:
        fh.write(line + "\n")


def core(acc):
    return str(acc or "").split(".", 1)[0]


MCR_CONTIGS = set()


def _init(mcr):
    global MCR_CONTIGS
    MCR_CONTIGS = mcr


def parse_one(task):
    """(meta, cds rows, protein records, sequence or None) for one record."""
    path, assembly = task
    p = Path(path)
    try:
        if p.name.endswith(".gz"):
            with gzip.open(p, "rt") as fh:
                rec = SeqIO.read(fh, "genbank")
        else:
            rec = SeqIO.read(p, "genbank")
    except Exception as exc:                                    # noqa: BLE001
        return None, [], [], None, f"{p.name}: {type(exc).__name__}"

    acc = rec.id
    nuc = core(acc)
    is_mcr = nuc in MCR_CONTIGS
    try:
        seq = str(rec.seq)
    except (UndefinedSequenceError, Exception):                 # noqa: BLE001
        seq = ""

    meta = {
        "nucleotide": acc,
        "nuc_core": nuc,
        "description": rec.description,
        "organism": rec.annotations.get("organism", ""),
        "length": len(seq) or int(getattr(rec, "__len__", lambda: 0)()),
        "assembly": assembly,
        "contig_class": "mcr_contig" if is_mcr else "coex_contig",
        "source_file": str(p),
    }

    cds, prots = [], []
    for f in rec.features:
        if f.type != "CDS":
            continue
        try:
            start, end, strand = int(f.location.start), int(f.location.end), f.location.strand
        except Exception:                                       # noqa: BLE001
            continue
        pid = (f.qualifiers.get("protein_id") or [""])[0]
        cds.append({
            "nucleotide": acc,
            "nuc_core": nuc,
            "assembly": assembly,
            "start": start,
            "end": end,
            "strand": 1 if strand in (None, 1) else -1,
            "gene": (f.qualifiers.get("gene") or [""])[0],
            "product": (f.qualifiers.get("product") or [""])[0],
            "protein_id": pid,
        })
        tr = (f.qualifiers.get("translation") or [""])[0]
        if tr:
            prots.append(f">{pid or 'unknown'}|{acc}|{start}_{end}\n{tr}\n")

    return meta, cds, prots, (seq if (is_mcr and seq) else None), None


def collect_tasks():
    """Every record on disk, with the assembly its directory names."""
    tasks, seen = [], set()
    for root in GB_ROOTS:
        if not root.is_dir():
            log(f"[INFO] absent, skipped: {root}")
            continue
        for d in sorted(p for p in root.iterdir() if p.is_dir()):
            assembly = "" if d.name == "NO_ASM" else d.name
            for f in sorted(d.rglob("*.gb*")):
                key = core(f.name)
                if key in seen:
                    continue                     # a patched record replaces nothing
                seen.add(key)
                tasks.append((str(f), assembly))
    return tasks


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    if not IPG.exists():
        log(f"[FATAL] missing {IPG}")
        sys.exit(2)
    mcr = set(pd.read_parquet(IPG, columns=["nucleotide"])["nucleotide"].map(core))
    log(f"[INIT] {len(mcr):,} contigs carry an mcr gene")

    tasks = collect_tasks()
    log(f"[INFO] {len(tasks):,} GenBank records to read on {THREADS} workers")

    metas, cds_rows = [], []
    failed = no_seq = 0
    faa = open(OUT_DIR / "nuccore_proteins.faa", "w")
    fna = open(OUT_DIR / "nuccore_contigs.fna", "w")
    with ProcessPoolExecutor(max_workers=THREADS, initializer=_init, initargs=(mcr,)) as ex:
        for i, (meta, cds, prots, seq, err) in enumerate(ex.map(parse_one, tasks, chunksize=16), 1):
            if err:
                failed += 1
                log(f"[WARN] {err}")
                continue
            metas.append(meta)
            cds_rows.extend(cds)
            faa.writelines(prots)
            if seq:
                fna.write(f">{meta['nucleotide']} {meta['organism']}\n{seq}\n")
            elif meta["contig_class"] == "mcr_contig":
                no_seq += 1
            if i % 2000 == 0:
                log(f"[PROG] {i:,}/{len(tasks):,}  cds so far {len(cds_rows):,}")
    faa.close()
    fna.close()

    df_meta = pd.DataFrame(metas)
    df_cds = pd.DataFrame(cds_rows)
    df_meta.to_parquet(OUT_DIR / "nuccore_meta.parquet", index=False)
    df_cds.to_parquet(OUT_DIR / "cds_features.parquet", index=False)

    n_mcr = int((df_meta["contig_class"] == "mcr_contig").sum())
    log(f"[DONE] contigs {len(df_meta):,} ({n_mcr:,} with mcr, {len(df_meta) - n_mcr:,} co-occurring)")
    log(f"[DONE] CDS {len(df_cds):,}   records that would not parse {failed}   mcr contigs with no sequence {no_seq}")


if __name__ == "__main__":
    main()
