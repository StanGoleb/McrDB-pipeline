#!/usr/bin/env python3
import os
import time
import requests
import pandas as pd
from datetime import datetime
from pathlib import Path

# ==============================
# KONFIGURACJA
# ==============================
ROOT = Path(os.environ["MGR_ROOT"])
INPUT_FILE = ROOT / "data/mmseqs/raw/mmsseqBestResults-23_06.m8"
OUTPUT_FASTA = ROOT / "data/mmseqs/processed/mmseqs_targets.faa"
LOGFILE = ROOT / "logs/fetch_proteins_from_mmseqs.log"
BATCH_SIZE = 100
DELAY = 0.2
API_KEY = os.environ.get("NCBI_API_KEY", "")
EMAIL = os.environ.get("EDIRECT_EMAIL", "")
LOGFILE.parent.mkdir(exist_ok=True, parents=True)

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
# 1 Wczytaj dane .m8
# ==============================
columns = [
    "query", "target", "pident", "alnlen", "mismatch", "gapopen",
    "qstart", "qend", "sstart", "send", "evalue", "bitscore"
]

log(f"[INIT] Wczytywanie pliku wyników: {INPUT_FILE}")
df = pd.read_csv(INPUT_FILE, sep="\t", names=columns)
log(f"[INFO] Załadowano {len(df):,} rekordów")

# ==============================
# 2 Wyciągnij unikalne targety
# ==============================
unique_targets = df["target"].unique().tolist()
log(f"[INFO] Znaleziono {len(unique_targets):,} unikalnych targetów")

# ==============================
# 3 Pobieranie sekwencji z NCBI
# ==============================
def fetch_batch(ids):
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    params = {
        "db": "protein",
        "id": ",".join(ids),
        "rettype": "fasta",
        "retmode": "text",
        "email": EMAIL,
    }
    if API_KEY and API_KEY != "YOUR_NCBI_API_KEY":
        params["api_key"] = API_KEY
    try:
        r = requests.get(url, params=params, timeout=30)
        r.raise_for_status()
        return r.text
    except Exception as e:
        log(f"[WARN] Batch {ids[0]}–{ids[-1]}: {e}")
        return ""

log("[INIT] Rozpoczynam pobieranie sekwencji z NCBI...")
with open(OUTPUT_FASTA, "w") as out_f:
    for i in range(0, len(unique_targets), BATCH_SIZE):
        batch = unique_targets[i:i+BATCH_SIZE]
        fasta_data = fetch_batch(batch)
        out_f.write(fasta_data)
        log(f"[PROG] Pobierano batch {i//BATCH_SIZE + 1}/{len(unique_targets)//BATCH_SIZE + 1}")
        time.sleep(DELAY)

log(f"[DONE] Zapisano sekwencje FASTA → {OUTPUT_FASTA}")

