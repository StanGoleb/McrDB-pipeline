#!/usr/bin/env python3
"""
Retry fetching IPG + nuccore GenBank for missing proteins (debug mode)
"""

import os
import time
import requests
import pandas as pd
from pathlib import Path
from Bio import SeqIO
from datetime import datetime

# =====================================
# KONFIGURACJA
# =====================================
ROOT = Path("/nfs/users/sgol/mgr")
DEBUG = ROOT / "data/debug"
DEBUG.mkdir(exist_ok=True, parents=True)

LOG = DEBUG / "retry_debug.log"
IPG_OUT = DEBUG / "ipg_retry"
NUCCORE_OUT = DEBUG / "nuccore_retry"
PARSED_OUT = DEBUG / "assemblies_parsed_retry"
for d in (IPG_OUT, NUCCORE_OUT, PARSED_OUT):
    d.mkdir(exist_ok=True, parents=True)

API_KEY = "bd201c31bce68ed6c19e8cbdc90749351008"
EMAIL = "sp.golebiews@student.uw.edu.pl"
MAX_WORKERS = 4
BATCH = 50
TIMEOUT = 60
DELAY = 0.4

def log(msg):
    ts = datetime.now().strftime("[%Y-%m-%d %H:%M:%S]")
    line = f"{ts} {msg}"
    print(line, flush=True)
    with open(LOG, "a") as f:
        f.write(line + "\n")

# =====================================
# 1️⃣ Wczytaj listy ID do retry
# =====================================
no_ipg_file = DEBUG / "no_ipg_hit.txt"
gb_miss_file = DEBUG / "gb_or_parse_miss.txt"
if not no_ipg_file.exists() or not gb_miss_file.exists():
    raise SystemExit("Brak plików no_ipg_hit.txt / gb_or_parse_miss.txt w katalogu debug")

no_ipg_ids = [x.strip() for x in no_ipg_file.read_text().splitlines() if x.strip()]
gb_miss_ids = [x.strip() for x in gb_miss_file.read_text().splitlines() if x.strip()]
log(f"[INIT] Łącznie {len(no_ipg_ids)} NO_IPG_HIT i {len(gb_miss_ids)} GB_OR_PARSE_MISS do ponowienia")

# =====================================
# 2️⃣ Retry IPG dla NO_IPG_HIT
# =====================================
def fetch_ipg_batch(ids_batch):
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    params = {
        "db": "ipg", "retmode": "xml",
        "api_key": API_KEY, "email": EMAIL, "tool": "ipg_retry"
    }
    try:
        r = requests.get(url, params={**params, "id": ",".join(ids_batch)}, timeout=TIMEOUT)
        if r.status_code != 200:
            raise RuntimeError(f"HTTP {r.status_code}")
        return r.text
    except Exception as e:
        log(f"[ERROR] IPG fetch batch {ids_batch[0]}…: {e}")
        return ""

ipg_results = []
for i in range(0, len(no_ipg_ids), BATCH):
    batch = no_ipg_ids[i:i + BATCH]
    xml_text = fetch_ipg_batch(batch)
    (IPG_OUT / f"ipg_batch_{i//BATCH+1:03d}.xml").write_text(xml_text)
    log(f"[IPG] Batch {i//BATCH+1}/{len(no_ipg_ids)//BATCH+1} zapisany")
    time.sleep(DELAY)

log("[IPG] Wszystkie batche zapisane (surowe XML w data/debug/ipg_retry)")

# =====================================
# 3️⃣ Dla GB_OR_PARSE_MISS: pobierz nuccore GB
# =====================================
ipg_full = pd.read_parquet(ROOT / "data/ipg/raw/ipg_full.parquet")
sub = ipg_full[ipg_full["query_accession"].isin(gb_miss_ids)]
nucs = sorted(set(sub["nucleotide"].dropna()))
log(f"[NUCCORE] Znaleziono {len(nucs)} nucleotide do pobrania (dla GB_OR_PARSE_MISS)")

def fetch_gb(nuc_id):
    out = NUCCORE_OUT / f"{nuc_id}.gb"
    if out.exists() and out.stat().st_size > 0:
        return "skip"
    try:
        r = requests.post(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
            data={
                "db": "nuccore", "id": nuc_id,
                "rettype": "gbwithparts", "retmode": "text",
                "api_key": API_KEY, "email": EMAIL,
            },
            timeout=TIMEOUT
        )
        if r.status_code != 200 or "LOCUS" not in r.text:
            log(f"[WARN] Empty GB: {nuc_id} ({r.status_code})")
            return "empty"
        out.write_text(r.text)
        return "ok"
    except Exception as e:
        log(f"[ERROR] GB fetch {nuc_id}: {e}")
        return "fail"

stats = {"ok":0,"skip":0,"empty":0,"fail":0}
for nuc in nucs:
    st = fetch_gb(nuc)
    stats[st] += 1
    time.sleep(DELAY)

log(f"[NUCCORE] Wyniki: ok={stats['ok']} skip={stats['skip']} empty={stats['empty']} fail={stats['fail']}")

# =====================================
# 4️⃣ Parsowanie pobranych GB z Biopython
# =====================================
meta_records, cds_records = [], []
for gb_file in NUCCORE_OUT.glob("*.gb"):
    try:
        rec = SeqIO.read(gb_file, "genbank")
        meta_records.append({
            "nucleotide": rec.id,
            "description": rec.description,
            "length": len(rec.seq),
            "source_file": gb_file.name
        })
        for feat in rec.features:
            if feat.type != "CDS":
                continue
            pid = feat.qualifiers.get("protein_id", [""])[0]
            meta = {
                "nucleotide": rec.id,
                "protein_id": pid,
                "gene": feat.qualifiers.get("gene", [""])[0],
                "product": feat.qualifiers.get("product", [""])[0],
                "start": int(feat.location.start),
                "end": int(feat.location.end),
                "strand": int(feat.location.strand),
            }
            cds_records.append(meta)
    except Exception as e:
        log(f"[PARSE_ERROR] {gb_file.name}: {e}")

pd.DataFrame(meta_records).to_parquet(PARSED_OUT / "nuccore_meta_retry.parquet", index=False)
pd.DataFrame(cds_records).to_parquet(PARSED_OUT / "cds_features_retry.parquet", index=False)
log(f"[DONE] Parsowanie zakończone — zapisano {len(cds_records):,} rekordów CDS w {PARSED_OUT}")
