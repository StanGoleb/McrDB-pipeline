#!/usr/bin/env python3
import os
import requests, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
import csv

# Hardcoded configuration (following your fetch_nuccore.py style)
ROOT = Path(os.environ["MCRDB_ROOT"])
CSV = ROOT / "summary" / "3103" / "assembly_to_nuc_all_from_ftp_updated.csv"
NUCCORE_DIR_NEW = ROOT / "data" / "nuccore" / "gb_3101_coex"
NUCCORE_DIR_OLD = ROOT / "data" / "nuccore" / "gb_3101"
LOGFILE = ROOT / "logs" / "fetch_nuccore_3101_coex.log"
API_KEY = os.environ.get("NCBI_API_KEY", "")
EMAIL = os.environ.get("EDIRECT_EMAIL", "")
THREADS = 16
TIMEOUT = 90
PROGRESS_EVERY = 10
RETRIES = 3
EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

NUCCORE_DIR_NEW.mkdir(parents=True, exist_ok=True)
LOGFILE.parent.mkdir(parents=True, exist_ok=True)

def log(msg):
    ts = datetime.now().strftime("[%Y-%m-%d %H:%M:%S]")
    line = f"{ts} {msg}"
    print(line, flush=True)
    try:
        with open(LOGFILE, "a") as f:
            f.write(line + "\n")
    except Exception:
        pass

def read_csv(csv_path):
    """Read CSV (tab-separated) with optional header and return list of (assembly, [nuc_ids])."""
    assemblies = []
    if not csv_path.exists():
        raise FileNotFoundError(f"{csv_path} not found")
    with open(csv_path, "r") as fh:
        first = fh.readline().rstrip("\n")
        # if the first line looks like a comma header, skip it
        if first.lower().startswith("assembly,") or first.lower().startswith("assembly\t"):
            pass
        else:
            # first line is data
            fh.seek(0)
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            asm = parts[0].strip() if len(parts) >= 1 else ""
            acc_field = parts[2].strip() if len(parts) >= 3 else ""
            if not acc_field:
                nucs = []
            else:
                nucs = [a.strip() for a in acc_field.split(",") if a.strip()]
            assemblies.append((asm, nucs))
    return assemblies

# requests session (transport retry for transient network errors)
session = requests.Session()
session.headers.update({"User-Agent": f"mgr-fetcher ({EMAIL})"})

def fetch_nucleotide(nuc_id, asm_id, session):
    outdir = NUCCORE_DIR_NEW / asm_id
    outdir.mkdir(parents=True, exist_ok=True)
    outpath = outdir / f"{nuc_id}.gb"

    # skip if already present in new dir
    if outpath.exists() and outpath.stat().st_size > 0:
        return ("skip", nuc_id)

    # skip if present in old gb_3101 dir
    altpath = NUCCORE_DIR_OLD / asm_id / f"{nuc_id}.gb"
    if altpath.exists() and altpath.stat().st_size > 0:
        return ("skip", nuc_id)

    data = {
        "db": "nuccore",
        "id": nuc_id,
        "retmode": "text",
        "rettype": "gbwithparts",
        "email": EMAIL,
        "api_key": API_KEY,
    }

    for attempt in range(1, RETRIES + 1):
        try:
            r = session.post(EFETCH_URL, data=data, timeout=TIMEOUT)
            txt = r.text or ""
            if r.status_code == 200 and "LOCUS" in txt:
                with open(outpath, "w") as f:
                    f.write(txt)
                return ("ok", nuc_id)
            else:
                log(f"[WARN] efetch returned code={r.status_code} for {nuc_id} (asm {asm_id}), len={len(txt)}; attempt {attempt}/{RETRIES}")
                if attempt < RETRIES:
                    time.sleep(2 ** attempt)
                    continue
                return ("empty", nuc_id)
        except Exception as e:
            log(f"[ERROR] exception fetching {nuc_id} (asm {asm_id}) attempt {attempt}/{RETRIES}: {e}")
            if attempt < RETRIES:
                time.sleep(2 ** attempt)
                continue
            return ("error", f"{nuc_id}:{e}")
    return ("error", nuc_id)

def process_assembly(asm, nucs):
    if not nucs:
        log(f"[ASM] {asm}: no nucleotide accessions, skipping")
        return {"asm": asm, "total": 0, "ok": 0, "skip": 0, "empty": 0, "error": 0}

    log(f"\n[ASM] {asm}: {len(nucs)} contig(s) to check")
    done = skip = empty = err = 0
    total = len(nucs)

    with ThreadPoolExecutor(THREADS) as ex:
        futs = {ex.submit(fetch_nucleotide, n, asm, session): n for n in nucs}
        for i, fut in enumerate(as_completed(futs), 1):
            try:
                s, info = fut.result()
            except Exception as e:
                s = "error"
                info = f"exception:{e}"
                log(f"[ERROR] Unhandled exception for {asm}: {e}")
            if s == "ok":
                done += 1
            elif s == "skip":
                skip += 1
            elif s == "empty":
                empty += 1
            else:
                err += 1
            if i % PROGRESS_EVERY == 0 or i == total:
                log(f"[PROG] {asm}: {i}/{total} ok={done} skip={skip} empty={empty} err={err}")

    log(f"[ASM DONE] {asm}: total={total} ok={done} skip={skip} empty={empty} err={err}")
    return {"asm": asm, "total": total, "ok": done, "skip": skip, "empty": empty, "error": err}

def main():
    try:
        assemblies = read_csv(CSV)
    except Exception as e:
        log(f"[FATAL] Cannot read CSV {CSV}: {e}")
        raise SystemExit(2)

    log(f"[INIT] Loading the assembly list from {CSV}: {len(assemblies):,} entries")
    overall = {"total_assemblies": len(assemblies), "processed": 0, "total_contigs": 0, "ok":0, "skip":0, "empty":0, "error":0}

    for idx, (asm, nucs) in enumerate(assemblies, 1):
        log(f"Processing assembly {idx}/{len(assemblies)}: {asm}")
        res = process_assembly(asm, nucs)
        overall["processed"] += 1
        overall["total_contigs"] += res.get("total", 0)
        overall["ok"] += res.get("ok", 0)
        overall["skip"] += res.get("skip", 0)
        overall["empty"] += res.get("empty", 0)
        overall["error"] += res.get("error", 0)

    log("\n[SUMMARY]")
    log(f"  assemblies processed: {overall['processed']}/{overall['total_assemblies']}")
    log(f"  total contigs considered: {overall['total_contigs']}")
    log(f"  ok fetched: {overall['ok']}")
    log(f"  skipped (already present): {overall['skip']}")
    log(f"  empty responses: {overall['empty']}")
    log(f"  errors: {overall['error']}")
    log("[DONE] Fetch nuccore gb_3101_coex finished")

if __name__ == "__main__":
    main()
