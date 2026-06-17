"""
Step 4: Naprawia / planuje naprawę data/nuccore/gb_coex względem kanonu z data/nuccore/gb.

ZAŁOŻENIA:
- data/nuccore/gb jest IMMUTABLE i definiuje kanon:
    GCF_* -> contigi RefSeq
    GCA_* -> contigi GenBank
- data/nuccore/gb_coex ma zostać do tego dopasowane
- NIE ruszamy data/nuccore/gb
- NIE kopiujemy nic z gb do gb_coex
- NIE robimy "gołego rename" RS<->GB pliku, bo accession w środku pliku też musi się zgadzać

LOGIKA:
Dla każdego assembly:
  1. kanon contig namespace ustalamy z gb/
  2. z NCBI pair map wyznaczamy canonical contigi oczekiwane dla tego assembly
  3. dla każdego canonical contiga:
      - jeśli już jest w gb_coex -> keep
      - jeśli jest w gb/       -> skip_present_in_gb
      - jeśli w gb_coex jest tylko alternate accession -> fetch_required_alt_present
      - jeśli nie ma go nigdzie -> fetch_required
  4. extras w gb_coex:
      - WGS master -> delete/ignore
      - inne extra -> investigate_extra

TRYBY:
- --dry-run     : nic nie zmienia, tylko raportuje plan
- bez dry-run   : wykonuje tylko bezpieczne usuwanie WGS masterów z gb_coex
                  (reszta nadal jest planowana/reportowana, nie pobierana)

OUTPUT:
- audit/repair_gb_coex/
    repair_actions.parquet / .csv
    missing_to_fetch.parquet / .csv
    summary.txt
"""

import argparse
import json
import logging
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


def looks_like_wgs_master(acc_no_ver: str | None) -> bool:
    """
    WGS master records mają zwykle formy:
      ABCD00000000
      ABCDEF000000000
    czyli litery + same zera na końcu.
    """
    if not acc_no_ver:
        return False
    i = 0
    while i < len(acc_no_ver) and acc_no_ver[i].isalpha():
        i += 1
    if i == 0 or i == len(acc_no_ver):
        return False
    suffix = acc_no_ver[i:]
    return len(suffix) >= 6 and set(suffix) == {"0"}


def save(df: pd.DataFrame, outdir: Path, name: str) -> None:
    df.to_parquet(outdir / f"{name}.parquet", index=False)
    df.to_csv(outdir / f"{name}.csv", index=False)
    log.info(f"  → {name}: {len(df):,} rekordów")


def load_ncbi_reports(reports_dir: Path) -> tuple[dict, dict]:
    seq_map = {}
    asm_map = {}
    json_files = sorted(reports_dir.glob("*.json"))
    log.info(f"Wczytuję {len(json_files):,} plików NCBI JSON...")
    for jf in tqdm(json_files, desc="Ładowanie NCBI JSON"):
        acc = jf.stem
        data = json.loads(jf.read_text())
        seq_map[acc] = data.get("sequence_reports", [])
        asm_map[acc] = data.get("dataset_report")
    return seq_map, asm_map


def build_pair_lookup(seq_reports: list[dict]) -> dict:
    """
    lookup[acc_no_ver] = {
        refseq_acc, refseq_nv,
        genbank_acc, genbank_nv,
        role, length
    }
    dla obu accessionów z pary.
    """
    lookup = {}
    for sr in seq_reports:
        rs = sr.get("refseq_accession")
        gb = sr.get("genbank_accession")
        rec = {
            "refseq_acc": rs,
            "refseq_nv": strip_version(rs),
            "genbank_acc": gb,
            "genbank_nv": strip_version(gb),
            "role": sr.get("role"),
            "length": sr.get("length"),
        }
        if rec["refseq_nv"]:
            lookup[rec["refseq_nv"]] = rec
        if rec["genbank_nv"]:
            lookup[rec["genbank_nv"]] = rec
    return lookup


def preferred_acc(rec: dict, prefer_refseq: bool) -> str | None:
    if prefer_refseq:
        return rec.get("refseq_acc") or rec.get("genbank_acc")
    return rec.get("genbank_acc") or rec.get("refseq_acc")


def inventory_index(df: pd.DataFrame) -> dict:
    """
    index[assembly_acc][nucl_acc_no_ver] = {
        'nucl_acc': ...,
        'file_path': ...,
        'source': ...
    }
    """
    idx = {}
    for _, row in df.iterrows():
        asm = row["assembly_acc"]
        nv = row["nucl_acc_no_ver"]
        if pd.isna(nv):
            continue
        idx.setdefault(asm, {})
        idx[asm][nv] = {
            "nucl_acc": row["nucl_acc"],
            "file_path": row["file_path"],
            "source": row["source"],
        }
    return idx


def canonical_policy_from_gb(df_gb: pd.DataFrame) -> pd.DataFrame:
    grp = df_gb.groupby("assembly_acc")["is_refseq"].agg(["sum", "count"]).reset_index()
    grp = grp.rename(columns={"sum": "n_rs", "count": "n_total"})
    grp["n_gb"] = grp["n_total"] - grp["n_rs"]

    def pick_db(row):
        if row["n_rs"] > 0 and row["n_gb"] == 0:
            return "RS"
        if row["n_gb"] > 0 and row["n_rs"] == 0:
            return "GB"
        return "MIXED"

    grp["canonical_contig_db"] = grp.apply(pick_db, axis=1)
    grp["canonical_asm_type"] = grp["assembly_acc"].str[:3]
    return grp[["assembly_acc", "canonical_contig_db", "canonical_asm_type"]].copy()


def remove_file(path: Path, dry_run: bool) -> None:
    if not dry_run and path.exists():
        path.unlink()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--inventory-gb", default="audit/local_gb_inventory.parquet")
    parser.add_argument("--inventory-coex", default="audit/local_gb_coex_inventory.parquet")
    parser.add_argument("--ncbi-reports-dir", default="audit/ncbi_sequence_reports")
    parser.add_argument("--gb-root", default="data/nuccore/gb")
    parser.add_argument("--coex-root", default="data/nuccore/gb_coex")
    parser.add_argument("--outdir", default="audit/repair_gb_coex")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--delete-wgs-masters", action="store_true",
                        help="Usuń WGS master records z gb_coex")
    args = parser.parse_args()

    gb_root = Path(args.gb_root)
    coex_root = Path(args.coex_root)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    log.info("Ładuję inwentarze...")
    df_gb = pd.read_parquet(args.inventory_gb).copy()
    df_coex = pd.read_parquet(args.inventory_coex).copy()

    for df in (df_gb, df_coex):
        if "nucl_acc_no_ver" not in df.columns:
            df["nucl_acc_no_ver"] = df["nucl_acc"].apply(strip_version)
        if "is_refseq" not in df.columns:
            df["is_refseq"] = df["nucl_acc"].apply(is_refseq)

    policy_df = canonical_policy_from_gb(df_gb)
    bad_policy = policy_df[policy_df["canonical_contig_db"] == "MIXED"]
    if len(bad_policy):
        raise RuntimeError("gb/ nie jest spójne — wykryto MIXED assembly, przerywam.")

    policy_map = {
        row["assembly_acc"]: {
            "canonical_contig_db": row["canonical_contig_db"],
            "canonical_asm_type": row["canonical_asm_type"],
        }
        for _, row in policy_df.iterrows()
    }

    seq_map, _ = load_ncbi_reports(Path(args.ncbi_reports_dir))

    gb_idx = inventory_index(df_gb)
    coex_idx = inventory_index(df_coex)

    actions = []
    to_fetch = []

    all_assemblies = sorted(set(policy_map.keys()) | set(coex_idx.keys()))
    log.info(f"Assembly do analizy: {len(all_assemblies):,}")

    for asm_acc in tqdm(all_assemblies, desc="Repair gb_coex"):
        policy = policy_map.get(asm_acc)

        if policy is None:
            coex_files = coex_idx.get(asm_acc, {})
            for _, meta in coex_files.items():
                actions.append({
                    "assembly_acc": asm_acc,
                    "action": "investigate_no_gb_policy",
                    "current_acc": meta["nucl_acc"],
                    "target_acc": None,
                    "src_path": meta["file_path"],
                    "dst_path": None,
                    "reason": "assembly present in gb_coex but absent in gb canonical set",
                })
            continue

        prefer_refseq = (policy["canonical_contig_db"] == "RS")
        seq_reports = seq_map.get(asm_acc, [])
        pair_lookup = build_pair_lookup(seq_reports)

        coex_files = coex_idx.get(asm_acc, {})
        gb_files = gb_idx.get(asm_acc, {})

        expected_nv_set = set()
        expected_acc_map = {}

        seen_target_nv = set()
        for rec in pair_lookup.values():
            target_acc = preferred_acc(rec, prefer_refseq)
            target_nv = strip_version(target_acc)
            if not target_nv or target_nv in seen_target_nv:
                continue
            seen_target_nv.add(target_nv)
            expected_nv_set.add(target_nv)
            expected_acc_map[target_nv] = target_acc

        # 1) extras / mastery w coex
        for current_nv, meta in coex_files.items():
            current_path = Path(meta["file_path"])
            current_acc = meta["nucl_acc"]

            if current_nv not in pair_lookup:
                if looks_like_wgs_master(current_nv):
                    action = "delete_wgs_master" if args.delete_wgs_masters else "ignore_wgs_master"
                    actions.append({
                        "assembly_acc": asm_acc,
                        "action": action,
                        "current_acc": current_acc,
                        "target_acc": None,
                        "src_path": str(current_path),
                        "dst_path": None,
                        "reason": "extra file in gb_coex not present in NCBI sequence_reports; detected as WGS master",
                    })
                    if args.delete_wgs_masters:
                        remove_file(current_path, args.dry_run)
                else:
                    actions.append({
                        "assembly_acc": asm_acc,
                        "action": "investigate_extra",
                        "current_acc": current_acc,
                        "target_acc": None,
                        "src_path": str(current_path),
                        "dst_path": None,
                        "reason": "extra file in gb_coex not present in NCBI sequence_reports and not WGS master",
                    })

        # 2) canonical contigs expected for coex, ale bez dublowania gb
        for target_nv in expected_nv_set:
            target_acc = expected_acc_map[target_nv]
            target_file = coex_root / asm_acc / f"{target_acc}.gb"

            # canonical jest już poprawnie w coex
            if target_nv in coex_files:
                current_meta = coex_files[target_nv]
                current_path = Path(current_meta["file_path"])
                if current_meta["nucl_acc"] == target_acc:
                    actions.append({
                        "assembly_acc": asm_acc,
                        "action": "keep",
                        "current_acc": current_meta["nucl_acc"],
                        "target_acc": target_acc,
                        "src_path": str(current_path),
                        "dst_path": str(target_file),
                        "reason": "canonical file already present in gb_coex",
                    })
                    continue

            # canonical contig już jest w gb -> NIE dublujemy do coex
            if target_nv in gb_files:
                actions.append({
                    "assembly_acc": asm_acc,
                    "action": "skip_present_in_gb",
                    "current_acc": gb_files[target_nv]["nucl_acc"],
                    "target_acc": target_acc,
                    "src_path": gb_files[target_nv]["file_path"],
                    "dst_path": str(target_file),
                    "reason": "canonical contig already present in gb; do not duplicate in gb_coex",
                })
                continue

            rec = pair_lookup[target_nv]
            alt_nv = rec["genbank_nv"] if prefer_refseq else rec["refseq_nv"]
            alt_acc = rec["genbank_acc"] if prefer_refseq else rec["refseq_acc"]

            if alt_nv and alt_nv in coex_files:
                actions.append({
                    "assembly_acc": asm_acc,
                    "action": "fetch_required_alt_present",
                    "current_acc": coex_files[alt_nv]["nucl_acc"],
                    "target_acc": target_acc,
                    "src_path": coex_files[alt_nv]["file_path"],
                    "dst_path": str(target_file),
                    "reason": "alternate accession exists in gb_coex, but canonical file must be fetched, not renamed blindly",
                })
                to_fetch.append({
                    "assembly_acc": asm_acc,
                    "target_acc": target_acc,
                    "target_acc_no_ver": target_nv,
                    "target_db": "RS" if prefer_refseq else "GB",
                    "alt_acc_in_coex": alt_acc,
                    "already_in_gb": False,
                    "reason": "canonical contig absent from gb_coex and gb; alternate accession present in gb_coex",
                })
                continue

            actions.append({
                "assembly_acc": asm_acc,
                "action": "fetch_required",
                "current_acc": None,
                "target_acc": target_acc,
                "src_path": None,
                "dst_path": str(target_file),
                "reason": "canonical contig missing locally; fetch required",
            })
            to_fetch.append({
                "assembly_acc": asm_acc,
                "target_acc": target_acc,
                "target_acc_no_ver": target_nv,
                "target_db": "RS" if prefer_refseq else "GB",
                "alt_acc_in_coex": None,
                "already_in_gb": False,
                "reason": "canonical contig absent from gb_coex and gb; fetch required",
            })

    df_actions = pd.DataFrame(actions)
    df_fetch = pd.DataFrame(to_fetch)

    save(df_actions, outdir, "repair_actions")
    if len(df_fetch):
        save(df_fetch, outdir, "missing_to_fetch")

    summary = {
        "dry_run": args.dry_run,
        "delete_wgs_masters": args.delete_wgs_masters,
        "n_actions": len(df_actions),
        "n_keep": int((df_actions["action"] == "keep").sum()) if len(df_actions) else 0,
        "n_skip_present_in_gb": int((df_actions["action"] == "skip_present_in_gb").sum()) if len(df_actions) else 0,
        "n_fetch_required_alt_present": int((df_actions["action"] == "fetch_required_alt_present").sum()) if len(df_actions) else 0,
        "n_fetch_required": int((df_actions["action"] == "fetch_required").sum()) if len(df_actions) else 0,
        "n_delete_wgs_master": int((df_actions["action"] == "delete_wgs_master").sum()) if len(df_actions) else 0,
        "n_ignore_wgs_master": int((df_actions["action"] == "ignore_wgs_master").sum()) if len(df_actions) else 0,
        "n_investigate_extra": int((df_actions["action"] == "investigate_extra").sum()) if len(df_actions) else 0,
        "n_investigate_no_gb_policy": int((df_actions["action"] == "investigate_no_gb_policy").sum()) if len(df_actions) else 0,
        "n_missing_to_fetch": len(df_fetch),
    }

    summary_txt = "\n".join([f"{k}: {v}" for k, v in summary.items()])
    print(summary_txt)
    (outdir / "summary.txt").write_text(summary_txt + "\n")
    log.info("Step 4 done.")


if __name__ == "__main__":
    main()
