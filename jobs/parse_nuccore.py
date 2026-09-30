#!/usr/bin/env python3
"""Read every fetched GenBank record once.

Both trees are read here: data/nuccore/gb holds the contigs that carry an mcr
gene, data/nuccore/gb_coex the other contigs of the same assemblies, and
gb_patch what a re-fetch filled in. A contig is called an mcr contig when the
deduplicated set puts an mcr gene on it, not because of which directory its
record happens to sit in.

Once is the point. The record carries the isolate's whole description - where it
was taken, from what host, on what date, and which organism it is - and every
stage that wanted any of it used to open the same file again: one to look for
the Third Party Annotation keyword, another to read the source feature. Three
passes over 3.3 million files for three subsets of one record. They are taken
here instead, and stage 22 reads the table; the stage that did nothing but
flag TPA is gone.

Two fields are new, and were sitting in the deposits unread: the source
feature's taxon db_xref, and the ORGANISM lineage. Without the second, nothing
above genus can be counted at all, because the genus is otherwise only ever
recovered by splitting the organism string.

Outputs, all under data/assemblies/parsed:
  nuccore_meta.parquet     one row per contig: length, assembly, class, the
                           source feature, taxid, lineage and the TPA flag
  cds_features.parquet     every CDS with its coordinates and product
  nuccore_proteins.faa     the CDS translations the annotation stages search
  nuccore_contigs.fna      the sequences of the mcr contigs, for the contig-level
                           tools; the rest would add terabases nothing reads
"""
import gzip
import os
import re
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


# Qualifiers of the source feature that describe the isolate rather than the
# sequence. Stage 23 builds the protein table's src_ columns out of these.
SOURCE_QUALIFIERS = ("organism", "strain", "geo_loc_name", "lat_lon",
                     "collection_date", "isolation_source", "host", "plasmid",
                     "note", "db_xref", "submitter_seqid", "mol_type")
RE_TPA = re.compile(r"(?:\bTPA\b|TPA:|Third\s+Party\s+Annotation)", re.IGNORECASE)
RE_TAXON = re.compile(r"taxon:(\d+)")


def normalize_list(v):
    """A qualifier is a list even when it holds one value; join it."""
    return ";".join(str(x) for x in v) if isinstance(v, list) else v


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

    src = {}
    for f in rec.features:
        if f.type == "source":
            src = {k: normalize_list(v) for k, v in f.qualifiers.items()}
            break

    # The ORGANISM block, which Biopython hands over already split into an
    # ordered list from domain down to genus. Rank is not recorded, so what a
    # given element is has to be worked out downstream from its suffix and its
    # position; the point here is only to keep the line.
    lineage = "; ".join(rec.annotations.get("taxonomy") or [])
    m = RE_TAXON.search(str(src.get("db_xref") or ""))

    keywords = rec.annotations.get("keywords") or []
    tpa_text = " ".join([rec.description or "",
                         str(rec.annotations.get("comment") or ""),
                         ";".join(str(k) for k in keywords)])

    meta = {
        "nucleotide": acc,
        "nuc_core": nuc,
        "description": rec.description,
        # The source feature and the ORGANISM header name the same organism;
        # the feature is what the protein table has always read, so it wins, and the
        # header stands in when a record carries no source feature at all.
        "organism": src.get("organism") or rec.annotations.get("organism", ""),
        "taxid": int(m.group(1)) if m else None,
        "lineage": lineage,
        "length": len(seq) or int(getattr(rec, "__len__", lambda: 0)()),
        "assembly": assembly,
        "contig_class": "mcr_contig" if is_mcr else "coex_contig",
        "is_tpa": bool(RE_TPA.search(tpa_text)),
        "source_file": str(p),
    }
    for q in SOURCE_QUALIFIERS:
        if q != "organism":
            meta[q] = src.get(q)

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
    n_tax = int(df_meta["taxid"].notna().sum())
    n_lin = int((df_meta["lineage"].fillna("") != "").sum())
    n_tpa = int(df_meta["is_tpa"].sum())
    log(f"[DONE] taxid {n_tax:,} ({n_tax / max(len(df_meta), 1) * 100:.1f}%)   "
        f"lineage {n_lin:,} ({n_lin / max(len(df_meta), 1) * 100:.1f}%)   "
        f"flagged TPA {n_tpa:,}")


if __name__ == "__main__":
    main()
