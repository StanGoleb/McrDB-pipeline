"""CDS context for the unannotated candidates whose contigs were never parsed.

Section 4.2b cannot judge insertion sequences or conjugation machinery around
the candidate clusters because their contigs have 0-20% CDS coverage: the
GenBank records were never fetched, so `contig_cds` has nothing for them.

This stage closes that gap, but deliberately does NOT keep the GenBank files.
The shared NFS volume is effectively full, and these records include multi-Mb
chromosomes; storing them would exhaust it. Each record is therefore fetched,
parsed in memory and discarded, and only its CDS table is written out. No
distance cut-off is applied: the comparison in 4.2b would otherwise rest on an
arbitrary window, so the full contig is kept and distance to the mcr gene is
computed downstream, where any threshold can be varied and shown.

Input   data/results/candidates/candidate_targets.tsv
        (nuc_accession, assembly, mcrdb_id, cluster_rep)
Output  data/results/candidates/candidate_cds.tsv   CDS in the mcr window
        data/results/candidates/candidate_fetch_log.tsv  per-accession outcome

Run through pipeline/28_fetch_parse_candidate_cds.sh.
"""
import io
import os
import sys
import time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

import requests
from Bio import SeqIO

ROOT = Path(os.environ["MGR_ROOT"])
OUT_DIR = ROOT / "data" / "results" / "candidates"
OUT_DIR.mkdir(parents=True, exist_ok=True)
TARGETS = OUT_DIR / "candidate_targets.tsv"
CDS_OUT = OUT_DIR / "candidate_cds.tsv"
LOG_OUT = OUT_DIR / "candidate_fetch_log.tsv"

_RAW_KEY = os.environ.get("NCBI_API_KEY", "").strip()
# The checked-in .env still carries the placeholder; sending it makes NCBI
# reject the request outright ("API key invalid"), which is worse than sending
# no key at all - unauthenticated efetch works, just at a lower rate limit.
API_KEY = "" if (not _RAW_KEY or "PASTE" in _RAW_KEY.upper() or len(_RAW_KEY) < 20) else _RAW_KEY
EMAIL = os.environ.get("EDIRECT_EMAIL", "")
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
THREADS = int(os.environ.get("CAND_THREADS", "3" if not API_KEY else "8"))  # NCBI rate limit
# No distance cut-off by default. A window here would be an arbitrary number
# that the 4.2b comparison then rests on; the whole contig is parsed instead and
# any window can be derived afterwards by filtering on distance to the mcr gene.
# Set CAND_WINDOW to a positive bp value only to reproduce an older run.
WINDOW = int(os.environ.get("CAND_WINDOW", "0"))
RETRIES = 3
TIMEOUT = 180


def fetch(acc):
    data = {"db": "nuccore", "id": acc, "rettype": "gbwithparts", "retmode": "text"}
    if API_KEY:
        data["api_key"] = API_KEY
    if EMAIL:
        data["email"] = EMAIL
    for attempt in range(1, RETRIES + 1):
        try:
            r = requests.post(EFETCH, data=data, timeout=TIMEOUT)
            if r.status_code == 200 and r.text.startswith("LOCUS"):
                return r.text
        except Exception:
            pass
        time.sleep(2 * attempt)
    return None


def cds_rows(text, acc, assembly, mcr_prot):
    """Every CDS on the contig (or, if WINDOW>0, those within it of the mcr gene)."""
    rec = SeqIO.read(io.StringIO(text), "genbank")
    feats = []
    for f in rec.features:
        if f.type != "CDS":
            continue
        pid = (f.qualifiers.get("protein_id") or [""])[0]
        try:
            start = int(f.location.start) + 1
            end = int(f.location.end)
        except Exception:
            continue
        prod = (f.qualifiers.get("product") or [""])[0]
        strand = 1 if f.location.strand in (None, 1) else -1
        feats.append((start, end, strand, prod, pid))

    anchors = [f for f in feats if mcr_prot and f[4].split(".")[0] == mcr_prot.split(".")[0]]
    if not anchors:
        return None, "mcr_cds_not_found"

    keep = []
    for start, end, strand, prod, pid in feats:
        if WINDOW <= 0 or any(not (end < a[0] - WINDOW or start > a[1] + WINDOW) for a in anchors):
            is_mcr = 1 if (start, end) in {(a[0], a[1]) for a in anchors} else 0
            keep.append((acc.split(".")[0], assembly, start, end, strand, prod, pid, is_mcr))
    return keep, "ok"


def main():
    targets = []
    with open(TARGETS) as fh:
        next(fh)
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 5 and p[0]:
                targets.append((p[0], p[1], p[2], p[3], p[4]))
    scope = f"window +/-{WINDOW} bp" if WINDOW > 0 else "whole contig, no distance cut-off"
    print(f"[candidates] {len(targets)} contigs to fetch, {scope}", flush=True)

    done = 0
    with open(CDS_OUT, "w") as out, open(LOG_OUT, "w") as log:
        out.write("nuc_core\tassembly\tstart\tend\tstrand\tproduct\tprotein_id\tis_mcr\n")
        log.write("nuc_accession\tcluster_rep\tstatus\tn_cds\n")

        def work(t):
            acc, asm, mid, rep, mcr_prot = t
            text = fetch(acc)
            if text is None:
                return t, None, "fetch_failed"
            try:
                rows, status = cds_rows(text, acc, asm, mcr_prot)
            except Exception as exc:                       # noqa: BLE001
                return t, None, f"parse_error_{type(exc).__name__}"
            return t, rows, status

        with ThreadPoolExecutor(max_workers=THREADS) as pool:
            for (acc, asm, mid, rep, _), rows, status in pool.map(work, targets):
                done += 1
                n = len(rows) if rows else 0
                if rows:
                    for r in rows:
                        out.write("\t".join(str(x) for x in r) + "\n")
                log.write(f"{acc}\t{rep}\t{status}\t{n}\n")
                if done % 100 == 0:
                    out.flush(); log.flush()
                    print(f"[candidates] {done}/{len(targets)}", flush=True)

    print(f"[candidates] done, wrote {CDS_OUT}", flush=True)


if __name__ == "__main__":
    main()
