#!/usr/bin/env python3
"""Fetch the GenBank record of every contig the analysis needs.

Two sets, both derived from the deduplicated table rather than from a list kept
by hand:

  the contigs that carry a candidate mcr gene            -> data/nuccore/gb
  the other contigs of the assemblies those sit in       -> data/nuccore/gb_coex

The second set is what makes it possible to ask whether a gene found next to mcr
is elsewhere in the same genome; the contig list per assembly comes from NCBI
datasets and is cached, so a re-run does not query it again. A contig with no
assembly accession is filed under NO_ASM.

Records already on disk are skipped, so the stage can be resubmitted.
"""
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(os.environ["MCRDB_ROOT"])
IPG = ROOT / "data/ipg/dedup/ipg_dedup.parquet"
GB_MCR = ROOT / "data/nuccore/gb"
GB_SIBLING = ROOT / "data/nuccore/gb_coex"
GB_PATCH = ROOT / "data/nuccore/gb_patch"
ASM_CONTIGS = ROOT / "data/nuccore/assembly_contigs.tsv"
LOGFILE = ROOT / "logs/fetch_nuccore.log"

API_KEY = os.environ.get("NCBI_API_KEY", "")
EMAIL = os.environ.get("EDIRECT_EMAIL", "")
if not API_KEY or "PASTE" in API_KEY.upper() or len(API_KEY) < 20:
    API_KEY = ""          # an invalid key is rejected outright, no key just rate-limits
THREADS = int(os.environ.get("NUCCORE_THREADS", "8" if API_KEY else "3"))
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
RETRIES, TIMEOUT = 3, 180

session = requests.Session()
session.headers.update({"User-Agent": f"mcrdb-fetcher ({EMAIL})"})


def log(msg):
    line = f"{datetime.now():[%Y-%m-%d %H:%M:%S]} {msg}"
    print(line, flush=True)
    LOGFILE.parent.mkdir(parents=True, exist_ok=True)
    with open(LOGFILE, "a") as fh:
        fh.write(line + "\n")


def core(acc):
    return str(acc or "").split(".", 1)[0]


def on_disk(nuc):
    for root in (GB_MCR, GB_SIBLING, GB_PATCH):
        if not root.is_dir():
            continue
        for hit in root.glob(f"*/{core(nuc)}*.gb*"):
            if hit.stat().st_size > 0:
                return True
    return False


def fetch(nuc, outdir):
    outdir.mkdir(parents=True, exist_ok=True)
    outpath = outdir / f"{nuc}.gb"
    data = {"db": "nuccore", "id": nuc, "rettype": "gbwithparts", "retmode": "text"}
    if API_KEY:
        data["api_key"] = API_KEY
    if EMAIL:
        data["email"] = EMAIL
    for attempt in range(1, RETRIES + 1):
        try:
            r = session.post(EFETCH, data=data, timeout=TIMEOUT)
            if r.status_code == 200 and r.text.startswith("LOCUS"):
                outpath.write_text(r.text)
                return "ok"
        except Exception:                                        # noqa: BLE001
            pass
        time.sleep(2 * attempt)
    return "failed"


def assembly_contigs(assemblies):
    """Every contig of each assembly, from NCBI datasets, cached on disk."""
    cache = {}
    if ASM_CONTIGS.exists():
        for line in ASM_CONTIGS.read_text().splitlines()[1:]:
            parts = line.split("\t")
            if len(parts) == 2:
                cache[parts[0]] = parts[1].split(",") if parts[1] else []
    todo = [a for a in assemblies if a not in cache]
    log(f"[INFO] contig lists: {len(cache):,} cached, {len(todo):,} to look up")
    for i, asm in enumerate(todo, 1):
        try:
            out = subprocess.run(
                ["datasets", "summary", "genome", "accession", asm,
                 "--report", "sequence", "--as-json-lines"],
                capture_output=True, text=True, timeout=180, check=False,
            ).stdout
            accs = []
            for line in out.splitlines():
                if not line.strip():
                    continue
                rec = json.loads(line)
                acc = rec.get("genbank_accession") or rec.get("refseq_accession")
                if acc:
                    accs.append(acc)
            cache[asm] = accs
        except Exception as exc:                                  # noqa: BLE001
            log(f"[WARN] {asm}: contig list failed: {type(exc).__name__}")
            cache[asm] = []
        if i % 200 == 0:
            log(f"[PROG] contig lists {i:,}/{len(todo):,}")
    ASM_CONTIGS.parent.mkdir(parents=True, exist_ok=True)
    with open(ASM_CONTIGS, "w") as fh:
        fh.write("assembly\tcontigs\n")
        for asm, accs in sorted(cache.items()):
            fh.write(f"{asm}\t{','.join(accs)}\n")
    return cache


def run(tasks, label):
    done = {"ok": 0, "failed": 0, "skip": 0}
    with ThreadPoolExecutor(THREADS) as ex:
        futs = {}
        for nuc, outdir in tasks:
            if on_disk(nuc):
                done["skip"] += 1
                continue
            futs[ex.submit(fetch, nuc, outdir)] = nuc
        for i, fut in enumerate(as_completed(futs), 1):
            done[fut.result()] += 1
            if i % 200 == 0:
                log(f"[PROG] {label} {i:,}/{len(futs):,}  {done}")
    log(f"[DONE] {label}: {done}")
    return done


def main():
    if not IPG.exists():
        sys.exit(f"missing {IPG}")
    ipg = pd.read_parquet(IPG, columns=["nucleotide", "assembly"])
    mcr = {}
    for nuc, asm in zip(ipg["nucleotide"], ipg["assembly"]):
        if isinstance(nuc, str) and nuc:
            mcr.setdefault(nuc, asm if isinstance(asm, str) and asm else "")
    log(f"[INIT] {len(mcr):,} contigs carry a candidate")

    run([(nuc, GB_MCR / (asm or "NO_ASM")) for nuc, asm in mcr.items()], "mcr contigs")

    assemblies = sorted({a for a in mcr.values() if a})
    contigs = assembly_contigs(assemblies)
    have = {core(n) for n in mcr}
    siblings = [(acc, GB_SIBLING / asm)
                for asm in assemblies for acc in contigs.get(asm, [])
                if core(acc) not in have]
    log(f"[INIT] {len(siblings):,} other contigs in those assemblies")
    run(siblings, "co-occurring contigs")


if __name__ == "__main__":
    main()
