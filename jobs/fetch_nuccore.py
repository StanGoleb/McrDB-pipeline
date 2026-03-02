#!/usr/bin/env python3
import pandas as pd, requests, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime

ROOT = Path("/nfs/users/sgol/mgr")
META = pd.read_parquet(ROOT / "data/ipg/dedup/ipg_dedup.parquet")
NUCCORE_DIR = ROOT / "data/nuccore/gb"
NUCCORE_DIR.mkdir(parents=True, exist_ok=True)
LOGFILE = ROOT / "logs/fetch_nuccore.log"
API_KEY="bd201c31bce68ed6c19e8cbdc90749351008"
EMAIL="sp.golebiews@student.uw.edu.pl"
THREADS = 8
TIMEOUT = 90

def log(msg):
    ts = datetime.now().strftime("[%Y-%m-%d %H:%M:%S]")
    line = f"{ts} {msg}"
    print(line, flush=True)
    with open(LOGFILE, "a") as f: f.write(line + "\n")

def fetch_nucleotide(nuc_id, asm_id, session):
    outdir = NUCCORE_DIR / asm_id
    outdir.mkdir(parents=True, exist_ok=True)
    outpath = outdir / f"{nuc_id}.gb"

    if outpath.exists() and outpath.stat().st_size > 0:
        return ("skip", nuc_id)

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
        with open(outpath, "w") as f:
            f.write(txt)
        return ("ok", nuc_id)
    except Exception as e:
        return ("error", f"{nuc_id}: {e}")

def main():
    log(f"[INIT] Ładowanie metadanych IPG ({len(META):,} rekordów)")
    assemblies = META["assembly"].dropna().unique().tolist()
    log(f"[INFO] Wykryto {len(assemblies):,} unikalnych assembly")

    session = requests.Session()
    session.headers.update({"User-Agent": f"mgr-fetcher ({EMAIL})"})

    for asm in assemblies:
        sub = META[META["assembly"] == asm]
        nucs = sub["nucleotide"].dropna().unique().tolist()
        if not nucs: continue
        log(f"\n[ASM] {asm}: {len(nucs)} contigów")
        done = skip = empty = err = 0

        with ThreadPoolExecutor(THREADS) as ex:
            futs = [ex.submit(fetch_nucleotide, n, asm, session) for n in nucs]
            for i, fut in enumerate(as_completed(futs), 1):
                s, info = fut.result()
                if s == "ok": done += 1
                elif s == "skip": skip += 1
                elif s == "empty": empty += 1
                else: err += 1
                if i % 10 == 0 or i == len(futs):
                    log(f"[PROG] {asm}: {i}/{len(futs)} ok={done} skip={skip} empty={empty} err={err}")

    log("[DONE] Fetch nuccore zakończony")

if __name__ == "__main__":
    main()
