#!/usr/bin/env python3
"""
Fetch missing nuccore .gb files listed in summary/3103/missing_nuccore_list.csv
and store them under data/nuccore/gb_3101/<assembly>/<nucleotide>.gb
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
import requests
import pandas as pd
import os
import sys

ROOT = Path(os.environ.get("MGR_ROOT", "/nfs/users/sgol/mgr"))
INPUT_CSV = Path(os.environ.get("INPUT_CSV", "summary/3103/missing_nuccore_list.csv"))
INPUT_CSV = ROOT / INPUT_CSV
NUCCORE_DIR = ROOT / "data" / "nuccore" / "gb_3101"
LOGFILE = ROOT / "logs" / "fetch_nuccore_3101.log"

API_KEY = os.environ.get("NUCCORE_API_KEY", "bd201c31bce68ed6c19e8cbdc90749351008")
EMAIL = os.environ.get("NUCCORE_EMAIL", "sp.golebiews@student.uw.edu.pl")
THREADS = int(os.environ.get("NUCCORE_THREADS", "8"))
TIMEOUT = int(os.environ.get("NUCCORE_TIMEOUT", "90"))

def log(msg):
    ts = datetime.now().strftime("[%Y-%m-%d %H:%M:%S]")
    line = f"{ts} {msg}"
    print(line, flush=True)
    try:
        LOGFILE.parent.mkdir(parents=True, exist_ok=True)
        with open(LOGFILE, "a") as f:
            f.write(line + "\n")
    except Exception:
        pass

def fetch_nucleotide(nuc_id, asm_id, session):
    outdir = NUCCORE_DIR / asm_id
    outdir.mkdir(parents=True, exist_ok=True)
    outpath = outdir / f"{nuc_id}.gb"
    try:
        if outpath.exists() and outpath.stat().st_size > 0:
            return ("skip", nuc_id)
    except Exception as e:
        return ("error", f"{nuc_id}: stat error: {e}")
    try:
        r = session.post(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
            data={
                "db": "nuccore",
                "id": nuc_id,
                "retmode": "text",
                "rettype": "gbwithparts",
                "email": EMAIL,
                "api_key": API_KEY
            },
            timeout=TIMEOUT,
        )
        txt = r.text or ""
        if r.status_code != 200 or "LOCUS" not in txt:
            return ("empty", nuc_id)
        with open(outpath, "w", encoding="utf-8") as f:
            f.write(txt)
        return ("ok", nuc_id)
    except Exception as e:
        return ("error", f"{nuc_id}: {e}")

def main():
    if not INPUT_CSV.exists():
        log(f"ERROR: missing input CSV: {INPUT_CSV}")
        sys.exit(2)

    log(f"[INIT] Reading missing list: {INPUT_CSV}")
    try:
        df = pd.read_csv(INPUT_CSV, dtype=str, keep_default_na=False)
    except Exception as e:
        log(f"ERROR: failed to read CSV {INPUT_CSV}: {e}")
        sys.exit(3)

    if "nucleotide" not in df.columns or "assembly" not in df.columns:
        log("ERROR: input CSV must contain columns 'nucleotide' and 'assembly'")
        sys.exit(4)

    df["nucleotide"] = df["nucleotide"].astype(str).str.strip()
    df["assembly"] = df["assembly"].astype(str).str.strip().replace("", "NO_ASM")
    df = df[df["nucleotide"] != ""]

    groups = {}
    for asm, sub in df.groupby("assembly"):
        nucs = sorted(sub["nucleotide"].dropna().unique().tolist())
        if nucs:
            groups[asm] = nucs

    total_pairs = sum(len(v) for v in groups.values())
    total_nucs = len(set(df["nucleotide"].tolist()))
    log(f"[INFO] Assemblies to fetch: {len(groups)}, total (nuc,asm) pairs: {total_pairs}, unique nucleotide accessions: {total_nucs}")
    log(f"[INFO] Writing to NUCCORE_DIR: {NUCCORE_DIR}")
    NUCCORE_DIR.mkdir(parents=True, exist_ok=True)

    session = requests.Session()
    session.headers.update({"User-Agent": f"mgr-fetcher ({EMAIL})"})

    overall_done = overall_skip = overall_empty = overall_err = 0

    for asm, nucs in sorted(groups.items(), key=lambda x: x[0].lower()):
        log(f"[ASM] {asm}: {len(nucs)} contig(s) to fetch")
        done = skip = empty = err = 0
        with ThreadPoolExecutor(max_workers=THREADS) as ex:
            futs = [ex.submit(fetch_nucleotide, n, asm, session) for n in nucs]
            for i, fut in enumerate(as_completed(futs), 1):
                try:
                    s, info = fut.result()
                except Exception as e:
                    s, info = ("error", f"exception: {e}")
                if s == "ok":
                    done += 1
                elif s == "skip":
                    skip += 1
                elif s == "empty":
                    empty += 1
                else:
                    err += 1
                if i % 10 == 0 or i == len(futs):
                    log(f"[PROG] {asm}: {i}/{len(futs)} ok={done} skip={skip} empty={empty} err={err}")

        overall_done += done
        overall_skip += skip
        overall_empty += empty
        overall_err += err

    log("[DONE] fetch_nuccore_3101 finished")
    log(f"SUMMARY: ok={overall_done} skip={overall_skip} empty={overall_empty} err={overall_err}")
    print()

if __name__ == "__main__":
    main()
