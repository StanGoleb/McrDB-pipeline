"""
Step 5: Naprawa gb_coex.

Faza A — usuwanie śmieci:
  - delete_wgs_master      (18 045)
  - investigate_extra      (   919) — ESTs, wrong namespace, stare wersje
  - [po Fazie B] fetch_required_alt_present — stare alternate-acc pliki

Faza B — pobieranie brakujących kanonicznych contigów (561 613):
  - fetch_required
  - fetch_required_alt_present  (pobieramy canonical, stary plik zostaje do usunięcia w A2)

Faza A2 — usuwanie starych alternate-acc plików (dopiero gdy canonical na dysku).

Skrypt jest w pełni RESUMABLE.
data/nuccore/gb NIE jest dotykane.

Typowe użycie:
  # 1. Faza A + B (WGS/śmieci delete + fetch):
  python jobs/audit_step5_repair.py

  # 2. Po zakończeniu B — usuń stare alternate-acc:
  python jobs/audit_step5_repair.py --phase A2

  # Dry-run:
  python jobs/audit_step5_repair.py --dry-run
"""

import argparse
import logging
import os
import re
import threading
import time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed

import pandas as pd
import requests
from tqdm import tqdm

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger(__name__)

EFETCH_URL  = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
MAX_RETRIES = 7

_rl_lock     = threading.Lock()
_last_req_ts = 0.0


# ─────────────────────────────────────────────────────────────────────────────
# Helpers
# ─────────────────────────────────────────────────────────────────────────────

def _throttle(rate: float) -> None:
    global _last_req_ts
    with _rl_lock:
        wait = (1.0 / rate) - (time.monotonic() - _last_req_ts)
        if wait > 0:
            time.sleep(wait)
        _last_req_ts = time.monotonic()


def _strip_ver(acc: str | None) -> str | None:
    return acc.rsplit(".", 1)[0] if acc and "." in acc else acc


def _remove(path: Path, dry_run: bool) -> bool:
    if dry_run:
        return True
    if path.exists():
        path.unlink()
        return True
    return False


# ─────────────────────────────────────────────────────────────────────────────
# NCBI efetch
# ─────────────────────────────────────────────────────────────────────────────

def _fetch_raw(
    accs: list[str],
    api_key: str,
    session: requests.Session,
    rate: float,
    timeout: int = 120,
) -> str | None:
    params = {
        "db":      "nuccore",
        "id":      ",".join(accs),
        "rettype": "gb",
        "retmode": "text",
        "api_key": api_key,
    }
    for attempt in range(MAX_RETRIES):
        _throttle(rate)
        try:
            r = session.get(EFETCH_URL, params=params, timeout=timeout)
        except (requests.exceptions.Timeout, requests.exceptions.ConnectionError) as exc:
            delay = 10 * 2 ** attempt
            log.warning(f"Network error ({exc}), retry {attempt+1}/{MAX_RETRIES}, wait {delay}s")
            time.sleep(delay)
            continue

        if r.status_code == 200:
            return r.text
        if r.status_code == 429:
            delay = 20 * 2 ** attempt
            log.warning(f"429 rate-limited, wait {delay}s (attempt {attempt+1})")
            time.sleep(delay)
        elif r.status_code in (500, 502, 503, 504):
            delay = 10 * 2 ** attempt
            log.warning(f"HTTP {r.status_code}, retry {attempt+1}/{MAX_RETRIES}, wait {delay}s")
            time.sleep(delay)
        else:
            log.error(f"HTTP {r.status_code} for {accs[:3]}: {r.text[:300]}")
            return None

    log.error(f"Exhausted {MAX_RETRIES} retries for batch starting {accs[0]}")
    return None


_VER_RE = re.compile(r"^VERSION\s+(\S+)", re.MULTILINE)


def _parse_gb_records(text: str) -> list[str]:
    records, buf = [], []
    for line in text.splitlines(keepends=True):
        buf.append(line)
        if line.rstrip() == "//":
            records.append("".join(buf))
            buf = []
    if buf and "".join(buf).strip():
        records.append("".join(buf))
    return records


def _acc_of_record(record: str) -> str | None:
    m = _VER_RE.search(record)
    return m.group(1) if m else None


# ─────────────────────────────────────────────────────────────────────────────
# FAZA A — usuwanie śmieci
# ─────────────────────────────────────────────────────────────────────────────

def phase_a(df_actions: pd.DataFrame, dry_run: bool) -> None:
    to_delete = df_actions[
        df_actions["action"].isin(["delete_wgs_master", "investigate_extra"])
    ]
    log.info(f"[A] Pliki do usunięcia: {len(to_delete):,}  "
             f"(wgs_master={( df_actions['action']=='delete_wgs_master').sum():,}, "
             f"investigate_extra={(df_actions['action']=='investigate_extra').sum():,})")

    deleted = already_gone = 0
    for _, row in tqdm(to_delete.iterrows(), total=len(to_delete), desc="Faza A: usuwanie"):
        p = Path(row["src_path"])
        if p.exists():
            if not dry_run:
                p.unlink()
            deleted += 1
        else:
            already_gone += 1

    log.info(f"[A] Gotowe: deleted={deleted:,}, already_gone={already_gone:,}")


# ─────────────────────────────────────────────────────────────────────────────
# FAZA A2 — usuwanie starych alternate-acc plików
# ─────────────────────────────────────────────────────────────────────────────

def phase_a2(df_actions: pd.DataFrame, dry_run: bool) -> None:
    rows = df_actions[df_actions["action"] == "fetch_required_alt_present"]
    log.info(f"[A2] Alternate pliki do usunięcia (gdy canonical obecny): {len(rows):,}")

    deleted = no_canonical = already_gone = same_file = 0
    for _, row in tqdm(rows.iterrows(), total=len(rows), desc="Faza A2: del alt"):
        src = Path(row["src_path"])
        dst = Path(row["dst_path"])
        if src == dst:
            same_file += 1
            continue
        if not dst.exists():
            no_canonical += 1
            continue
        if not src.exists():
            already_gone += 1
            continue
        if not dry_run:
            src.unlink()
        deleted += 1

    log.info(f"[A2] deleted={deleted:,}, already_gone={already_gone:,}, "
             f"same_file={same_file:,}, canonical_missing={no_canonical:,}")
    if no_canonical:
        log.warning(f"[A2] {no_canonical:,} plików NIE usunięto — canonical jeszcze nie pobrany. "
                    "Uruchom ponownie po zakończeniu Fazy B.")


# ─────────────────────────────────────────────────────────────────────────────
# FAZA B — pobieranie
# ─────────────────────────────────────────────────────────────────────────────

def _process_batch(
    batch: list[dict],
    api_key: str,
    coex_root: Path,
    session: requests.Session,
    rate: float,
    dry_run: bool,
) -> tuple[int, int]:
    if dry_run:
        return len(batch), 0

    accs = [r["target_acc"] for r in batch]
    raw  = _fetch_raw(accs, api_key, session, rate)
    if raw is None:
        return 0, len(batch)

    records = _parse_gb_records(raw)
    rec_map: dict[str, str] = {}
    for rec in records:
        v = _acc_of_record(rec)
        if v:
            rec_map[v]             = rec
            rec_map[_strip_ver(v)] = rec

    n_ok = n_err = 0
    for row in batch:
        t_acc = row["target_acc"]
        t_nv  = row["target_acc_no_ver"]
        rec   = rec_map.get(t_acc) or rec_map.get(t_nv)

        if rec is None:
            log.warning(f"[B] Brak rekordu w odpowiedzi NCBI: {t_acc}")
            n_err += 1
            continue

        dst_dir = coex_root / row["assembly_acc"]
        dst_dir.mkdir(parents=True, exist_ok=True)
        dst_file = dst_dir / f"{t_acc}.gb"
        try:
            dst_file.write_text(rec)
            n_ok += 1
        except OSError as e:
            log.error(f"[B] Zapis {dst_file} nie udał się: {e}")
            n_err += 1

    return n_ok, n_err


def phase_b(
    df_fetch: pd.DataFrame,
    api_key: str,
    coex_root: Path,
    workers: int,
    batch_size: int,
    rate: float,
    dry_run: bool,
) -> None:
    # Resumable — pomiń już pobrane
    pending: list[dict] = []
    already_done = 0
    for row in df_fetch.itertuples(index=False):
        dst = coex_root / row.assembly_acc / f"{row.target_acc}.gb"
        if dst.exists():
            already_done += 1
        else:
            pending.append(row._asdict())

    log.info(f"[B] Do pobrania: {len(pending):,}  |  Już na dysku: {already_done:,}")
    if not pending:
        log.info("[B] Wszystkie contigi już pobrane.")
        return

    batches = [pending[i:i + batch_size] for i in range(0, len(pending), batch_size)]
    log.info(f"[B] {len(batches):,} batchy × {batch_size}  |  workers={workers}  |  rate={rate}/s")
    log.info(f"[B] Szacowany czas: ~{len(batches) / (rate / batch_size * workers * 0.8) / 3600:.1f}h")

    session = requests.Session()
    session.headers["User-Agent"] = "python-requests/repair-gb-coex"

    n_ok = n_err = 0
    lock = threading.Lock()

    def run(b: list[dict]) -> None:
        nonlocal n_ok, n_err
        ok, err = _process_batch(b, api_key, coex_root, session, rate, dry_run)
        with lock:
            n_ok  += ok
            n_err += err

    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(run, b) for b in batches]
        for f in tqdm(as_completed(futs), total=len(futs), desc="Faza B: efetch"):
            try:
                f.result()
            except Exception as exc:
                log.error(f"[B] Nieoczekiwany błąd batcha: {exc}")
                with lock:
                    n_err += batch_size

    log.info(f"[B] Zakończono: ok={n_ok:,}, errors={n_err:,}")
    if n_err:
        log.warning("[B] Błędy — uruchom ponownie, skrypt wznowi od miejsca przerwania.")


# ─────────────────────────────────────────────────────────────────────────────
# Main
# ─────────────────────────────────────────────────────────────────────────────

def main() -> None:
    ap = argparse.ArgumentParser(description="Step 5: naprawa gb_coex")
    ap.add_argument("--actions",    default="audit/repair_gb_coex/repair_actions.parquet")
    ap.add_argument("--to-fetch",   default="audit/repair_gb_coex/missing_to_fetch.parquet")
    ap.add_argument("--coex-root",  default="data/nuccore/gb_coex")
    ap.add_argument("--api-key",    default=os.environ.get("NCBI_API_KEY", ""))
    ap.add_argument("--workers",    type=int,   default=8)
    ap.add_argument("--batch-size", type=int,   default=50)
    ap.add_argument("--rate",       type=float, default=8.0,
                    help="Max żądań/s (z API key: ≤10)")
    ap.add_argument("--phase",      choices=["A", "B", "A2", "AB", "ABA2"], default="AB",
                    help="A=usuwanie śmieci, B=fetch, A2=usuwanie alt-acc po B (domyślnie: AB)")
    ap.add_argument("--dry-run",    action="store_true")
    args = ap.parse_args()

    coex_root = Path(args.coex_root)

    if args.dry_run:
        log.info("╔══ DRY RUN — żadne pliki nie zostaną zmienione ══╗")

    df_actions = pd.read_parquet(args.actions)
    log.info("Akcje w planie:")
    for action, cnt in df_actions["action"].value_counts().items():
        log.info(f"  {action}: {cnt:,}")

    if "A" in args.phase:
        log.info("\n=== FAZA A: USUWANIE ŚMIECI ===")
        phase_a(df_actions, args.dry_run)

    if "B" in args.phase:
        if not args.api_key and not args.dry_run:
            raise ValueError("Brak NCBI_API_KEY. Ustaw zmienną środowiskową lub podaj --api-key.")
        log.info("\n=== FAZA B: POBIERANIE ===")
        df_fetch = pd.read_parquet(args.to_fetch)
        log.info(f"Rekordów do pobrania: {len(df_fetch):,}")
        phase_b(df_fetch, args.api_key, coex_root,
                args.workers, args.batch_size, args.rate, args.dry_run)

    if "A2" in args.phase:
        log.info("\n=== FAZA A2: USUWANIE STARYCH ALTERNATE-ACC PLIKÓW ===")
        phase_a2(df_actions, args.dry_run)

    log.info("\nStep 5 done.")


if __name__ == "__main__":
    main()
