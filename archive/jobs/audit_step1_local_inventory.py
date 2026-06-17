"""
Step 1: Buduje lokalny inwentarz .gb.

Założenie nazewnictwa: plik nazywa się {accession}.gb
(standardowe dla pobrań z NCBI Entrez/Datasets).

Outputs:
  audit/local_gb_inventory.parquet      — assembly_acc, nucl_acc, source, file_path
  audit/local_gb_coex_inventory.parquet
  audit/no_asm_inventory.parquet
  audit/local_stats.txt
"""

import logging
import argparse
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed

import pandas as pd
from tqdm import tqdm

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger(__name__)

REFSEQ_PREFIXES = ("NC_", "NZ_", "NW_", "NM_", "NR_", "NG_", "NT_")


def is_refseq(acc: str) -> bool:
    return acc.startswith(REFSEQ_PREFIXES)


def scan_one_dir(args: tuple) -> dict:
    """Skanuje jeden katalog assembly. Zwraca dict z listą rekordów i flagą empty."""
    asm_dir, source = args
    asm_acc = asm_dir.name
    files = sorted(asm_dir.glob("*.gb"))
    records = []
    for f in files:
        acc = f.stem  # nazwa pliku = accession
        records.append({
            "assembly_acc":    asm_acc,
            "nucl_acc":        acc,
            "is_refseq":       is_refseq(acc),
            "source":          source,
            "file_path":       str(f),
        })
    return {"assembly_acc": asm_acc, "records": records, "empty": len(records) == 0}


def scan_dir(root: Path, source_label: str, workers: int,
             skip_subdirs: list[str] | None = None) -> tuple[list[dict], list[str]]:
    """
    Skanuje root/ równolegle.
    Zwraca (records, empty_asm_dirs).
    """
    skip_subdirs = set(skip_subdirs or [])
    asm_dirs = [
        (d, source_label)
        for d in sorted(root.iterdir())
        if d.is_dir() and d.name not in skip_subdirs
    ]
    log.info(f"  {root}: {len(asm_dirs)} katalogów")

    all_records: list[dict] = []
    empty_dirs:  list[str]  = []

    with ProcessPoolExecutor(max_workers=workers) as ex:
        futures = {ex.submit(scan_one_dir, item): item for item in asm_dirs}
        for fut in tqdm(as_completed(futures), total=len(futures), desc=source_label):
            result = fut.result()
            all_records.extend(result["records"])
            if result["empty"]:
                empty_dirs.append(result["assembly_acc"])

    return all_records, empty_dirs


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gb-dir",     default="data/nuccore/gb")
    parser.add_argument("--coex-dir",   default="data/nuccore/gb_coex")
    parser.add_argument("--outdir",     default="audit")
    parser.add_argument("--workers",    type=int, default=16)
    args = parser.parse_args()

    outdir  = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    gb_dir  = Path(args.gb_dir)
    coex_dir = Path(args.coex_dir)

    # ── gb/ (skip NO_ASM) ────────────────────────────────────────────────────
    log.info("=== gb/ ===")
    gb_records, gb_empty = scan_dir(gb_dir, "gb", args.workers,
                                    skip_subdirs=["NO_ASM"])
    df_gb = pd.DataFrame(gb_records)
    df_gb.to_parquet(outdir / "local_gb_inventory.parquet", index=False)
    log.info(f"gb/: {len(df_gb):,} plików, {df_gb['assembly_acc'].nunique():,} assembly")
    if gb_empty:
        log.warning(f"gb/ puste katalogi assembly: {len(gb_empty)}")
        pd.DataFrame({"assembly_acc": gb_empty}).to_csv(
            outdir / "gb_empty_dirs.csv", index=False)

    # ── gb_coex/ ─────────────────────────────────────────────────────────────
    log.info("=== gb_coex/ ===")
    coex_records, coex_empty = scan_dir(coex_dir, "gb_coex", args.workers)
    df_coex = pd.DataFrame(coex_records)
    df_coex.to_parquet(outdir / "local_gb_coex_inventory.parquet", index=False)
    log.info(f"gb_coex/: {len(df_coex):,} plików, {df_coex['assembly_acc'].nunique():,} assembly")
    if coex_empty:
        log.info(f"gb_coex/ puste katalogi (oczekiwane dla single-contig assembly): {len(coex_empty)}")
        pd.DataFrame({"assembly_acc": coex_empty}).to_csv(
            outdir / "coex_empty_dirs.csv", index=False)

    # ── NO_ASM/ ──────────────────────────────────────────────────────────────
    no_asm_dir = gb_dir / "NO_ASM"
    if no_asm_dir.exists():
        log.info("=== NO_ASM/ ===")
        no_asm_files = sorted(no_asm_dir.glob("*.gb"))
        log.info(f"NO_ASM/: {len(no_asm_files):,} plików")
        no_asm_records = [
            {
                "nucl_acc":  f.stem,
                "is_refseq": is_refseq(f.stem),
                "file_path": str(f),
            }
            for f in no_asm_files
        ]
        df_no_asm = pd.DataFrame(no_asm_records)
        df_no_asm.to_parquet(outdir / "no_asm_inventory.parquet", index=False)
    else:
        log.warning(f"Brak katalogu NO_ASM: {no_asm_dir}")

    # ── Statystyki ───────────────────────────────────────────────────────────
    gb_asm_dirs   = {d.name for d in gb_dir.iterdir()
                     if d.is_dir() and d.name != "NO_ASM"}
    coex_asm_dirs = {d.name for d in coex_dir.iterdir() if d.is_dir()}

    only_gb   = gb_asm_dirs   - coex_asm_dirs
    only_coex = coex_asm_dirs - gb_asm_dirs

    stats = f"""
=== LOKALNY INWENTARZ — STATYSTYKI ===

Katalogi assembly w gb/:     {len(gb_asm_dirs):>8,}
Katalogi assembly w gb_coex/:{len(coex_asm_dirs):>8,}

Katalogi TYLKO w gb/ (brak w gb_coex):     {len(only_gb):>6,}
Katalogi TYLKO w gb_coex/ (brak w gb):     {len(only_coex):>6,}

Pliki .gb w gb/:      {len(df_gb):>10,}
Pliki .gb w gb_coex/: {len(df_coex):>10,}
Pliki .gb w NO_ASM/:  {len(no_asm_files) if no_asm_dir.exists() else 'N/A':>10}

gb/ puste katalogi assembly:     {len(gb_empty):>6,}
gb_coex/ puste katalogi assembly:{len(coex_empty):>6,}  ← oczekiwane = single-contig assemblies
"""
    print(stats)
    (outdir / "local_stats.txt").write_text(stats)

    if only_gb:
        pd.DataFrame({"assembly_acc": sorted(only_gb)}).to_csv(
            outdir / "dirs_only_in_gb.csv", index=False)
    if only_coex:
        pd.DataFrame({"assembly_acc": sorted(only_coex)}).to_csv(
            outdir / "dirs_only_in_coex.csv", index=False)

    log.info("Step 1 done.")


if __name__ == "__main__":
    main()
