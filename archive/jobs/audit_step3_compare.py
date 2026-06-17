"""
Step 3: Porównuje lokalny inwentarz z danymi NCBI i generuje pełny raport.

Analizuje:
  1. Kompletność — czy każde assembly ma tyle samo contigów co w NCBI
     UWAGA: jeden contig = jedna para (refseq_acc, genbank_acc).
     Liczymy obecność jeśli mamy KTÓREKOLWIEK z pary.
  2. Brakujące contigi (brak ani RS ani GB lokalnie)
  3. Nadmiarowe contigi (są lokalnie, brak w NCBI)
  4. RefSeq vs GenBank na poziomie contigów (mamy GB, dostępny RS)
  5. RefSeq vs GenBank na poziomie assembly (GCA_ mimo dostępnego GCF_)
  6. Mieszane typy w jednym katalogu assembly
  7. NO_ASM — duplikaty z katalogów assembly
  8. NO_ASM — contigi dla których NCBI zna assembly
"""

import json
import logging
import argparse
from pathlib import Path

import pandas as pd
from tqdm import tqdm

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger(__name__)

REFSEQ_PREFIXES = ("NC_", "NZ_", "NW_", "NM_", "NR_", "NG_", "NT_")


def strip_version(acc: str | None) -> str | None:
    if acc and "." in acc:
        return acc.rsplit(".", 1)[0]
    return acc


def is_refseq(acc: str | None) -> bool:
    return bool(acc) and acc.startswith(REFSEQ_PREFIXES)


def save(df: pd.DataFrame, outdir: Path, name: str) -> None:
    df.to_parquet(outdir / f"{name}.parquet", index=False)
    df.to_csv(outdir / f"{name}.csv", index=False)
    log.info(f"  → {name}: {len(df):,} rekordów")


# ---------------------------------------------------------------------------
# Ładowanie NCBI JSON
# ---------------------------------------------------------------------------

def load_ncbi_reports(reports_dir: Path) -> tuple[dict, dict]:
    seq_map: dict = {}
    asm_map: dict = {}
    json_files = sorted(reports_dir.glob("*.json"))
    log.info(f"Wczytuję {len(json_files):,} plików NCBI JSON...")
    for jf in tqdm(json_files, desc="Ładowanie NCBI JSON"):
        acc = jf.stem
        try:
            data = json.loads(jf.read_text())
            seq_map[acc] = data.get("sequence_reports", [])
            asm_map[acc] = data.get("dataset_report")
        except Exception as e:
            log.warning(f"Nie mogę załadować {jf}: {e}")
    return seq_map, asm_map


def build_ncbi_contig_index(seq_reports: list[dict]) -> tuple[list[dict], dict]:
    """
    Buduje:
      contigs: lista unikalnych contigów z NCBI — jeden rekord = jedna para RS/GB
      lookup:  {acc_no_ver -> contig_record}  dla obu accessions (RS i GB)

    Kluczowa zasada: RS i GB to ten sam contig — wystarczy mieć jeden z nich.
    """
    contigs: list[dict] = []
    lookup:  dict       = {}

    for sr in seq_reports:
        rs = sr.get("refseq_accession")
        gb = sr.get("genbank_accession")
        rs_nv = strip_version(rs)
        gb_nv = strip_version(gb)

        record = {
            "refseq_acc":    rs,
            "genbank_acc":   gb,
            "refseq_nv":     rs_nv,
            "genbank_nv":    gb_nv,
            "role":          sr.get("role"),
            "length":        sr.get("length"),
        }
        contigs.append(record)

        # Rejestrujemy oba accessions jako klucze do tego samego rekordu
        if rs_nv:
            lookup[rs_nv] = record
        if gb_nv:
            lookup[gb_nv] = record

    return contigs, lookup


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--inventory-gb",     default="audit/local_gb_inventory.parquet")
    parser.add_argument("--inventory-coex",   default="audit/local_gb_coex_inventory.parquet")
    parser.add_argument("--no-asm-inventory", default="audit/no_asm_inventory.parquet")
    parser.add_argument("--ncbi-reports-dir", default="audit/ncbi_sequence_reports")
    parser.add_argument("--outdir",           default="audit/reports")
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # ── Ładowanie inwentarzy ─────────────────────────────────────────────────
    log.info("Ładuję lokalny inwentarz...")
    df_gb   = pd.read_parquet(args.inventory_gb)
    df_coex = pd.read_parquet(args.inventory_coex)

    for df in (df_gb, df_coex):
        if "nucl_acc_no_ver" not in df.columns:
            df["nucl_acc_no_ver"] = df["nucl_acc"].apply(strip_version)
        if "is_refseq" not in df.columns:
            df["is_refseq"] = df["nucl_acc"].apply(is_refseq)

    df_local = pd.concat([df_gb, df_coex], ignore_index=True)

    ncbi_dir = Path(args.ncbi_reports_dir)
    seq_map, asm_map = load_ncbi_reports(ncbi_dir)

    all_local_asms = set(df_local["assembly_acc"].unique())
    all_ncbi_asms  = set(seq_map.keys())

    log.info(f"Lokalne assembly: {len(all_local_asms):,}")
    log.info(f"NCBI assembly (pobrane): {len(all_ncbi_asms):,}")

    # ── ANALIZA 1: Kompletność ───────────────────────────────────────────────
    log.info("\n=== ANALIZA 1: Kompletność ===")

    completeness_rows   = []
    missing_contig_rows = []
    extra_contig_rows   = []

    for asm_acc in tqdm(all_local_asms | all_ncbi_asms, desc="Kompletność"):
        local_df   = df_local[df_local["assembly_acc"] == asm_acc]
        local_accs = set(local_df["nucl_acc_no_ver"].dropna())

        seq_reports = seq_map.get(asm_acc)

        if seq_reports is None:
            completeness_rows.append({
                "assembly_acc": asm_acc,
                "n_local":      len(local_df),
                "n_ncbi":       None,
                "n_missing":    None,
                "n_extra":      None,
                "status":       "ncbi_not_fetched",
            })
            continue

        ncbi_contigs, lookup = build_ncbi_contig_index(seq_reports)

        # Dla każdego contiga NCBI: czy mamy RS lub GB?
        missing_records = []
        for c in ncbi_contigs:
            rs_nv = c["refseq_nv"]
            gb_nv = c["genbank_nv"]
            have_rs = rs_nv in local_accs
            have_gb = gb_nv in local_accs
            if not have_rs and not have_gb:
                missing_records.append(c)
                missing_contig_rows.append({
                    "assembly_acc": asm_acc,
                    "refseq_acc":   c["refseq_acc"],
                    "genbank_acc":  c["genbank_acc"],
                    "role":         c["role"],
                })

        # Contigi lokalne których NCBI nie zna (ani RS ani GB)
        extra_local = local_accs - set(lookup.keys())
        for e in extra_local:
            rows = local_df[local_df["nucl_acc_no_ver"] == e]
            for _, row in rows.iterrows():
                extra_contig_rows.append({
                    "assembly_acc":  asm_acc,
                    "extra_acc":     e,
                    "nucl_acc_full": row.get("nucl_acc"),
                    "source":        row.get("source"),
                    "file_path":     row.get("file_path"),
                })

        n_ncbi    = len(ncbi_contigs)
        n_missing = len(missing_records)
        n_extra   = len(extra_local)
        status    = "ok" if (n_missing == 0 and n_extra == 0) else "mismatch"
        if n_ncbi == 0:
            status = "ncbi_empty"

        completeness_rows.append({
            "assembly_acc": asm_acc,
            "n_local":      len(local_df),
            "n_ncbi":       n_ncbi,
            "n_missing":    n_missing,
            "n_extra":      n_extra,
            "status":       status,
        })

    df_completeness = pd.DataFrame(completeness_rows)
    save(df_completeness, outdir, "completeness")
    if missing_contig_rows:
        save(pd.DataFrame(missing_contig_rows), outdir, "missing_contigs")
    if extra_contig_rows:
        save(pd.DataFrame(extra_contig_rows), outdir, "extra_contigs")

    # ── ANALIZA 2: RefSeq vs GenBank na poziomie contigów ────────────────────
    log.info("\n=== ANALIZA 2: RefSeq/GenBank contigi ===")

    rs_contig_issues: list[dict] = []

    for asm_acc in tqdm(all_local_asms, desc="RefSeq contigi"):
        seq_reports = seq_map.get(asm_acc)
        if not seq_reports:
            continue
        _, lookup = build_ncbi_contig_index(seq_reports)
        local_df  = df_local[df_local["assembly_acc"] == asm_acc]

        for _, row in local_df.iterrows():
            acc_nv      = row.get("nucl_acc_no_ver")
            local_is_rs = bool(row.get("is_refseq"))
            ncbi_rec    = lookup.get(acc_nv)

            if ncbi_rec is None:
                continue  # ekstra — wyłapany w analizie 1

            rs_available = ncbi_rec.get("refseq_acc")
            if not local_is_rs and rs_available:
                rs_contig_issues.append({
                    "assembly_acc":      asm_acc,
                    "local_acc":         row.get("nucl_acc"),
                    "source":            row.get("source"),
                    "issue":             "have_genbank_refseq_available",
                    "refseq_available":  rs_available,
                    "genbank_available": ncbi_rec.get("genbank_acc"),
                    "role":              ncbi_rec.get("role"),
                })

    if rs_contig_issues:
        save(pd.DataFrame(rs_contig_issues), outdir, "refseq_contig_issues")

    # ── ANALIZA 3: RefSeq vs GenBank na poziomie assembly ────────────────────
    log.info("\n=== ANALIZA 3: RefSeq/GenBank assembly ===")

    rs_asm_issues: list[dict] = []

    for asm_acc in sorted(all_local_asms):
        if not asm_acc.startswith("GCA_"):
            continue
        asm_info = asm_map.get(asm_acc)
        if not asm_info:
            continue
        try:
            paired = asm_info.get("assembly_info", {}).get("paired_assembly", {})
            gcf    = paired.get("accession", "")
            status = paired.get("status", "")
            if gcf.startswith("GCF_"):
                rs_asm_issues.append({
                    "local_asm_acc": asm_acc,
                    "gcf_available": gcf,
                    "paired_status": status,
                    "issue":         "have_gca_gcf_available",
                })
        except Exception:
            pass

    if rs_asm_issues:
        save(pd.DataFrame(rs_asm_issues), outdir, "refseq_assembly_issues")

    # ── ANALIZA 4: Mieszane typy w jednym katalogu assembly ──────────────────
    log.info("\n=== ANALIZA 4: Mieszane RefSeq/GenBank w jednym assembly dir ===")

    mixed_rows: list[dict] = []

    for asm_acc, grp in df_local.groupby("assembly_acc"):
        rs_count = int(grp["is_refseq"].sum())
        gb_count = int((~grp["is_refseq"]).sum())
        total    = len(grp)
        if rs_count > 0 and gb_count > 0:
            mixed_rows.append({
                "assembly_acc":  asm_acc,
                "total_contigs": total,
                "refseq_count":  rs_count,
                "genbank_count": gb_count,
                "pct_refseq":    round(100 * rs_count / total, 1),
            })

    if mixed_rows:
        save(pd.DataFrame(mixed_rows), outdir, "mixed_assembly_dirs")

    # ── ANALIZA 5: NO_ASM ────────────────────────────────────────────────────
    log.info("\n=== ANALIZA 5: NO_ASM ===")

    no_asm_path = Path(args.no_asm_inventory)
    n_no_asm_in_asm       = 0
    n_no_asm_has_ncbi_asm = 0

    if not no_asm_path.exists():
        log.warning(f"Brak pliku no_asm_inventory: {no_asm_path}")
    else:
        df_no_asm = pd.read_parquet(no_asm_path)
        if "nucl_acc_no_ver" not in df_no_asm.columns:
            df_no_asm["nucl_acc_no_ver"] = df_no_asm["nucl_acc"].apply(strip_version)

        log.info(f"NO_ASM: {len(df_no_asm):,} plików")

        # 5a: duplikaty z katalogów assembly
        local_nv_set = set(df_local["nucl_acc_no_ver"].dropna())
        dup_mask     = df_no_asm["nucl_acc_no_ver"].isin(local_nv_set)
        n_no_asm_in_asm = int(dup_mask.sum())
        if n_no_asm_in_asm:
            save(df_no_asm[dup_mask].copy(), outdir, "no_asm_duplicated_in_asm")

        # 5b: odwrotny indeks NCBI: nucl_acc_no_ver -> assembly_acc
        log.info("Buduję odwrotny indeks NCBI nucl_acc → assembly_acc...")
        ncbi_nucl_to_asm: dict[str, str] = {}
        for a_acc, reports in tqdm(seq_map.items(), desc="Budowanie indeksu"):
            for sr in reports:
                for key in ("refseq_accession", "genbank_accession"):
                    acc = sr.get(key)
                    if acc:
                        nv = strip_version(acc)
                        if nv:
                            ncbi_nucl_to_asm[nv] = a_acc

        no_asm_with_known_asm: list[dict] = []
        for _, row in df_no_asm.iterrows():
            nv  = row.get("nucl_acc_no_ver")
            asm = ncbi_nucl_to_asm.get(nv)
            if asm:
                no_asm_with_known_asm.append({
                    "nucl_acc":        row["nucl_acc"],
                    "nucl_acc_no_ver": nv,
                    "file_path":       row["file_path"],
                    "ncbi_assembly":   asm,
                    "issue":           "no_asm_but_ncbi_knows_assembly",
                })

        n_no_asm_has_ncbi_asm = len(no_asm_with_known_asm)
        if no_asm_with_known_asm:
            save(pd.DataFrame(no_asm_with_known_asm), outdir, "no_asm_has_ncbi_assembly")

        log.info(f"NO_ASM duplikaty z asm dirs:            {n_no_asm_in_asm:,}")
        log.info(f"NO_ASM z assembly wg NCBI (podejrzane): {n_no_asm_has_ncbi_asm:,}")

    # ── SUMMARY ──────────────────────────────────────────────────────────────
    n_ok          = int((df_completeness["status"] == "ok").sum())
    n_mismatch    = int((df_completeness["status"] == "mismatch").sum())
    n_ncbi_empty  = int((df_completeness["status"] == "ncbi_empty").sum())
    n_not_fetched = int((df_completeness["status"] == "ncbi_not_fetched").sum())

    summary = f"""
╔══════════════════════════════════════════════════════════╗
║                   AUDIT SUMMARY                          ║
╚══════════════════════════════════════════════════════════╝

Lokalne assembly łącznie:              {len(all_local_asms):>10,}
NCBI assembly pobrane:                 {len(all_ncbi_asms):>10,}

── Kompletność ────────────────────────────────────────────
  Kompletne (ok):                      {n_ok:>10,}
  Niekompletne / nadmiarowe:           {n_mismatch:>10,}
  NCBI pusta lista (suppressed?):      {n_ncbi_empty:>10,}
  Nie pobrano NCBI:                    {n_not_fetched:>10,}

── Contigi ────────────────────────────────────────────────
  Brakujące (brak ani RS ani GB):      {len(missing_contig_rows):>10,}
  Nadmiarowe (lokalnie, brak NCBI):    {len(extra_contig_rows):>10,}

── RefSeq / GenBank ───────────────────────────────────────
  Contigi: mamy GB, dostępny RS:       {len(rs_contig_issues):>10,}
  Assembly: mamy GCA_, dostępny GCF_:  {len(rs_asm_issues):>10,}
  Mieszane katalogi (RS+GB razem):     {len(mixed_rows):>10,}

── NO_ASM ─────────────────────────────────────────────────
  Duplikaty z katalogów assembly:      {n_no_asm_in_asm:>10,}
  NCBI zna assembly dla contiga:       {n_no_asm_has_ncbi_asm:>10,}

Raporty CSV/parquet → {outdir}/
"""
    print(summary)
    (outdir / "SUMMARY.txt").write_text(summary)
    log.info("Step 3 done.")


if __name__ == "__main__":
    main()
