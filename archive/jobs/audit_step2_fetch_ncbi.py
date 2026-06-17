"""
Step 2: Pobiera sequence_reports i dataset_report z NCBI Datasets API v2
dla każdego assembly accession znalezionego w Step 1.

Dla każdego assembly zapisuje: audit/ncbi_sequence_reports/{acc}.json
Skrypt jest w pełni RESUMABLE — pomija już pobrane pliki.

Endpoints:
  GET /datasets/v2/genome/accession/{acc}/sequence_reports?page_size=1000
  GET /datasets/v2/genome/accession/{acc}/dataset_report
"""

import json
import logging
import argparse
import os
import time
import threading
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed

import requests
import pandas as pd
from tqdm import tqdm

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(levelname)s %(message)s",
)
log = logging.getLogger(__name__)

DATASETS_API = "https://api.ncbi.nlm.nih.gov/datasets/v2"
PAGE_SIZE    = 1000
MAX_RETRIES  = 6
RATE_LIMIT   = 8.0  # req/s przy API key

_rl_lock       = threading.Lock()
_last_req_time = 0.0


# ---------------------------------------------------------------------------
# Rate-limited GET z exponential backoff
# ---------------------------------------------------------------------------

def _rate_limited_get(
    session: requests.Session,
    url: str,
    params: dict,
    api_key: str,
    timeout: int = 45,
) -> requests.Response:
    global _last_req_time

    all_params = dict(params)
    all_params["api_key"] = api_key

    for attempt in range(MAX_RETRIES):
        with _rl_lock:
            elapsed = time.time() - _last_req_time
            wait    = (1.0 / RATE_LIMIT) - elapsed
            if wait > 0:
                time.sleep(wait)
            _last_req_time = time.time()

        try:
            resp = session.get(url, params=all_params, timeout=timeout)

            if resp.status_code == 200:
                return resp

            if resp.status_code == 429:
                delay = 10 * (2 ** attempt)
                log.warning(f"429 rate-limited, czekam {delay}s (próba {attempt+1})")
                time.sleep(delay)
                continue

            if resp.status_code in (500, 502, 503, 504):
                delay = 5 * (2 ** attempt)
                log.warning(f"HTTP {resp.status_code} dla {url}, retry {attempt+1}/{MAX_RETRIES}")
                time.sleep(delay)
                continue

            return resp  # 404 lub inny — zwróć od razu

        except (requests.exceptions.Timeout,
                requests.exceptions.ConnectionError) as exc:
            delay = 5 * (2 ** attempt)
            log.warning(f"Request exception: {exc}, retry {attempt+1}/{MAX_RETRIES}, czekam {delay}s")
            time.sleep(delay)

    raise RuntimeError(f"Wyczerpano retries ({MAX_RETRIES}) dla: {url}")


# ---------------------------------------------------------------------------
# Fetch sequence_reports (z paginacją)
# ---------------------------------------------------------------------------

def fetch_sequence_reports(
    acc: str, api_key: str, session: requests.Session
) -> list[dict] | None:
    """
    Zwraca listę dicts lub None jeśli błąd serwera, [] jeśli 404.
    Klucz odpowiedzi API: "reports" (nie "sequence_reports"!).
    """
    url        = f"{DATASETS_API}/genome/accession/{acc}/sequence_reports"
    all_reports: list[dict] = []
    page_token: str | None  = None

    while True:
        params: dict = {"page_size": PAGE_SIZE}
        if page_token:
            params["page_token"] = page_token

        try:
            resp = _rate_limited_get(session, url, params, api_key)
        except RuntimeError as e:
            log.error(f"[{acc}] fetch_sequence_reports failed: {e}")
            return None

        if resp.status_code == 404:
            return []

        if resp.status_code != 200:
            log.error(f"[{acc}] HTTP {resp.status_code}: {resp.text[:200]}")
            return None

        data       = resp.json()
        reports    = data.get("reports", [])   # ← poprawiony klucz
        all_reports.extend(reports)

        page_token = data.get("next_page_token")
        if not page_token:
            break

    return all_reports


# ---------------------------------------------------------------------------
# Fetch dataset_report (paired GCA/GCF, organism, etc.)
# ---------------------------------------------------------------------------

def fetch_dataset_report(
    acc: str, api_key: str, session: requests.Session
) -> dict | None:
    url    = f"{DATASETS_API}/genome/accession/{acc}/dataset_report"
    params = {"page_size": 1}

    try:
        resp = _rate_limited_get(session, url, params, api_key)
    except RuntimeError as e:
        log.warning(f"[{acc}] fetch_dataset_report failed: {e}")
        return None

    if resp.status_code != 200:
        return None

    data    = resp.json()
    reports = data.get("reports", [])
    return reports[0] if reports else None


# ---------------------------------------------------------------------------
# Worker
# ---------------------------------------------------------------------------

def process_assembly(
    acc: str,
    api_key: str,
    out_dir: Path,
    session: requests.Session,
) -> dict:
    out_file   = out_dir / f"{acc}.json"
    error_file = out_dir / f"{acc}.ERROR"

    if out_file.exists():
        return {"assembly_acc": acc, "status": "cached", "n_sequences": None}

    if error_file.exists():
        return {"assembly_acc": acc, "status": "skipped_prev_error", "n_sequences": None}

    seq_reports = fetch_sequence_reports(acc, api_key, session)

    if seq_reports is None:
        error_file.touch()
        return {"assembly_acc": acc, "status": "error", "n_sequences": None}

    asm_info = fetch_dataset_report(acc, api_key, session)

    payload = {
        "assembly_acc":     acc,
        "sequence_reports": seq_reports,
        "dataset_report":   asm_info,
        "n_sequences":      len(seq_reports),
    }
    out_file.write_text(json.dumps(payload, ensure_ascii=False))

    return {"assembly_acc": acc, "status": "ok", "n_sequences": len(seq_reports)}


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--inventory-gb",   default="audit/local_gb_inventory.parquet")
    parser.add_argument("--inventory-coex", default="audit/local_gb_coex_inventory.parquet")
    parser.add_argument("--outdir",         default="audit/ncbi_sequence_reports")
    parser.add_argument("--api-key",        default=os.environ.get("NCBI_API_KEY", ""))
    parser.add_argument("--email",          default=os.environ.get("EDIRECT_EMAIL", ""))
    parser.add_argument("--workers",        type=int, default=5)
    parser.add_argument("--retry-errors",   action="store_true",
                        help="Usuń pliki .ERROR i ponów failed assemblies")
    args = parser.parse_args()

    if not args.api_key:
        raise ValueError("Ustaw NCBI_API_KEY lub podaj --api-key")

    out_dir = Path(args.outdir)
    out_dir.mkdir(parents=True, exist_ok=True)

    df_gb   = pd.read_parquet(args.inventory_gb)
    df_coex = pd.read_parquet(args.inventory_coex)

    all_accs = sorted(
        set(df_gb["assembly_acc"].unique()) |
        set(df_coex["assembly_acc"].unique())
    )
    log.info(f"Unikalnych assembly do pobrania: {len(all_accs):,}")

    if args.retry_errors:
        removed = sum(1 for ef in out_dir.glob("*.ERROR") if ef.unlink() or True)
        log.info(f"Usunięto {removed} plików .ERROR (retry)")

    pending = [
        acc for acc in all_accs
        if not (out_dir / f"{acc}.json").exists()
        and not (out_dir / f"{acc}.ERROR").exists()
    ]
    log.info(f"Już w cache: {len(all_accs) - len(pending):,}, do pobrania: {len(pending):,}")

    if not pending:
        log.info("Wszystkie assembly już pobrane!")
        return

    session = requests.Session()
    session.headers.update({
        "User-Agent": f"python-requests/audit (mailto:{args.email})"
    })

    results: list[dict] = []

    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futures = {
            ex.submit(process_assembly, acc, args.api_key, out_dir, session): acc
            for acc in pending
        }
        for fut in tqdm(as_completed(futures), total=len(futures), desc="NCBI fetch"):
            try:
                results.append(fut.result())
            except Exception as e:
                acc = futures[fut]
                log.error(f"Nieoczekiwany błąd dla {acc}: {e}")
                results.append({"assembly_acc": acc, "status": "exception", "n_sequences": None})

    df_res    = pd.DataFrame(results)
    n_ok      = (df_res["status"] == "ok").sum()
    n_error   = df_res["status"].isin(["error", "exception"]).sum()
    n_not_found = (df_res["n_sequences"] == 0).sum()

    log.info(f"\nFetch: ok={n_ok}, błędy={n_error}, nie_znalezione(404)={n_not_found}")
    df_res.to_parquet("audit/fetch_results.parquet", index=False)

    errors_df = df_res[df_res["status"].isin(["error", "exception"])]
    if len(errors_df):
        errors_df.to_csv("audit/fetch_errors.csv", index=False)
        log.warning(f"Zapisano {len(errors_df)} błędnych assembly → audit/fetch_errors.csv")
        log.warning("Uruchom z --retry-errors żeby ponowić.")


if __name__ == "__main__":
    main()
