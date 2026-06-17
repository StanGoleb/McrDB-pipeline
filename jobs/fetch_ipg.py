#!/usr/bin/env python3
import os
import time
import xml.etree.ElementTree as ET
from pathlib import Path
from datetime import datetime
from concurrent.futures import ThreadPoolExecutor, as_completed

import pandas as pd
import requests

# ==============================
# KONFIGURACJA
# ==============================
ROOT = Path(os.environ["MGR_ROOT"])
INPUT_FASTA = ROOT / "data/mmseqs/processed/mmseqs_targets.faa"
OUT_DIR = ROOT / "data/ipg/raw"
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT_PREFIX = OUT_DIR / "ipg_full"

LOGFILE = ROOT / "logs/fetch_ipg.log"
LOGFILE.parent.mkdir(exist_ok=True, parents=True)

API_KEY = os.environ.get("NCBI_API_KEY", "")
EMAIL = os.environ.get("EDIRECT_EMAIL", "")
BATCH = 50
MAX_WORKERS = 5
RATE_LIMIT_PER_SEC = 5
MAX_RETRIES = 5
TIMEOUT = 30

URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
HEADERS = {"User-Agent": f"ipg-bulk/1.0 ({EMAIL})"}
PARAMS = {
    "db": "ipg",
    "retmode": "xml",
    "email": EMAIL,
    "tool": "ipg_bulk",
}
if API_KEY and API_KEY != "YOUR_NCBI_API_KEY":
    PARAMS["api_key"] = API_KEY

# ==============================
# FUNKCJA LOGUJĄCA
# ==============================
def log(msg):
    ts = datetime.now().strftime("[%Y-%m-%d %H:%M:%S]")
    line = f"{ts} {msg}"
    print(line, flush=True)
    with open(LOGFILE, "a") as f:
        f.write(line + "\n")

# ==============================
# 1 Wyciągnięcie listy ID z FASTA
# ==============================
def get_ids_from_fasta(path):
    ids = []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                ids.append(line.split()[0][1:])
    return list(sorted(set(ids)))

log(f"[INIT] Wczytywanie FASTA: {INPUT_FASTA}")
unique_targets = get_ids_from_fasta(INPUT_FASTA)
log(f"[INFO] Znaleziono {len(unique_targets):,} unikalnych identyfikatorów")

# ==============================
# 2 Funkcja do pobierania IPG
# ==============================
def fetch_batch(ids_batch):
    for attempt in range(1, MAX_RETRIES + 1):
        try:
            r = requests.get(
                URL,
                params={**PARAMS, "id": ",".join(ids_batch)},
                headers=HEADERS,
                timeout=TIMEOUT,
            )
            if r.status_code != 200:
                raise RuntimeError(f"HTTP {r.status_code}")
            root = ET.fromstring(r.text)
            rows = []

            for rep in root.findall(".//IPGReport"):
                proteins = rep.findall(".//Protein")
                qacc = next((p.get("accver") for p in proteins if p.get("accver") in ids_batch), None)
                if not qacc:
                    continue

                prod = rep.find("Product")
                pname = prod.get("name") if prod is not None else None
                ptax = prod.get("taxid") if prod is not None else None

                for p in proteins:
                    pacc = p.get("accver")
                    porg = p.get("org")
                    ptid = p.get("taxid")
                    pstr = p.get("strain")
                    for cds in p.findall(".//CDS"):
                        rows.append({
                            "query_accession": qacc,
                            "protein": pacc,
                            "organism": porg,
                            "taxid": ptid,
                            "strain": pstr,
                            "nucleotide": cds.get("accver"),
                            "assembly": cds.get("assembly"),
                            "start": cds.get("start"),
                            "stop": cds.get("stop"),
                            "strand": cds.get("strand"),
                            "product_name": pname,
                            "product_taxid": ptax,
                        })
            time.sleep(1 / RATE_LIMIT_PER_SEC)
            return rows
        except Exception as e:
            log(f"[WARN] Batch {ids_batch[0]}... próba {attempt}/{MAX_RETRIES}: {e}")
            time.sleep(2 * attempt)
    log(f"[FAIL] Batch {ids_batch[0]} nieudany po {MAX_RETRIES} próbach")
    return []

# ==============================
# 3 Główna pętla pobierania
# ==============================
batches = [unique_targets[i:i + BATCH] for i in range(0, len(unique_targets), BATCH)]
log(f"[INFO] Podzielono na {len(batches)} batchy (rozmiar={BATCH})")

all_rows = []
with ThreadPoolExecutor(MAX_WORKERS) as ex:
    futs = [ex.submit(fetch_batch, b) for b in batches]
    for i, fut in enumerate(as_completed(futs), 1):
        batch_rows = fut.result()
        all_rows.extend(batch_rows)
        if i % 10 == 0 or i == len(futs):
            log(f"[PROG] {i}/{len(batches)} batchy zakończonych ({len(all_rows)} rekordów)")

# ==============================
# 4 Zapis wyników
# ==============================
df_ipg = pd.DataFrame(all_rows).drop_duplicates().reset_index(drop=True)
for c in ("start", "stop"):
    if c in df_ipg:
        df_ipg[c] = pd.to_numeric(df_ipg[c], errors="coerce")

log(f"[DONE] Zebrano {len(df_ipg):,} rekordów IPG")

df_ipg.to_csv(f"{OUT_PREFIX}.csv", index=False)
df_ipg.to_json(f"{OUT_PREFIX}.json", orient="records")
df_ipg.to_parquet(f"{OUT_PREFIX}.parquet", index=False)

log(f"[SAVED] Zapisano: {OUT_PREFIX}.csv / .json / .parquet")
