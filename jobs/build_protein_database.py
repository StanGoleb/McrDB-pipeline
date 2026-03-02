#!/usr/bin/env python3
import argparse
import re
import uuid
from pathlib import Path
from typing import Dict, Any

import pandas as pd
from Bio import SeqIO

# -----------------------------
# helpers
# -----------------------------

MCR_FAMILY_RE = re.compile(r"(mcr-\d+)", re.IGNORECASE)
MCR_SUBFAMILY_RE = re.compile(r"(mcr-\d+\.\d+)", re.IGNORECASE)


def extract_mcr_family(product: str) -> str:
    if not isinstance(product, str):
        return "missing"
    m = MCR_FAMILY_RE.search(product)
    return m.group(1).lower() if m else "missing"


def extract_mcr_subfamily(product: str) -> str:
    if not isinstance(product, str):
        return "missing"
    m = MCR_SUBFAMILY_RE.search(product)
    return m.group(1).lower() if m else "missing"


def normalize_list(v):
    if isinstance(v, list):
        return ";".join(str(x) for x in v)
    return v


def country_from_geo(geo: str) -> str | None:
    if not isinstance(geo, str):
        return None
    return geo.split(":")[0].strip()


# -----------------------------
# parse GenBank source features
# -----------------------------

def parse_nuccore_sources(gb_root: Path) -> Dict[str, Dict[str, Any]]:
    """
    Returns:
        dict[nucleotide_accession] -> source_metadata
    """
    meta = {}

    gb_files = list(gb_root.rglob("*.gb"))
    print(f"[INFO] Parsing {len(gb_files)} GenBank files")

    for gb in gb_files:
        try:
            for rec in SeqIO.parse(gb, "genbank"):
                src = None
                for f in rec.features:
                    if f.type == "source":
                        src = {k: normalize_list(v) for k, v in f.qualifiers.items()}
                        break

                if src is None:
                    continue

                geo = src.get("geo_loc_name")
                meta[rec.id] = {
                    "gb_file": gb.name,
                    "organism": src.get("organism"),
                    "strain": src.get("strain"),
                    "geo_loc_name": geo,
                    "country": country_from_geo(geo),
                    "lat_lon": src.get("lat_lon"),
                    "collection_date": src.get("collection_date"),
                    "isolation_source": src.get("isolation_source"),
                    "host": src.get("host"),
                    "plasmid": src.get("plasmid"),
                    "note": src.get("note"),
                    "db_xref": src.get("db_xref"),
                    "submitter_seqid": src.get("submitter_seqid"),
                    "mol_type": src.get("mol_type"),
                }
        except Exception as e:
            print(f"[WARN] failed parsing {gb}: {e}")

    print(f"[INFO] Parsed source metadata for {len(meta)} nuccore records")
    return meta


# -----------------------------
# main builder
# -----------------------------

def main(ipg_path: Path, gb_root: Path, out: Path):
    print("[INFO] Reading IPG deduplicated proteins")
    ipg = pd.read_parquet(ipg_path)

    print("[INFO] Parsing nuccore GenBank metadata (including NO_ASM)")
    nuccore_meta = parse_nuccore_sources(gb_root)

    rows = []
    missing_source = 0

    print("[INFO] Building protein database")

    for _, r in ipg.iterrows():
        nucleotide = r["nucleotide"]
        src = nuccore_meta.get(nucleotide)

        if src is None:
            missing_source += 1
            src = {}

        product = r["product_name"]

        rows.append({
            # --- IDs ---
            "protein_id": str(uuid.uuid4()),
            "protein_accession": r["protein"],
            "query_accession": r["query_accession"],
            "nucleotide_accession": nucleotide,
            "assembly_accession": r["assembly"],

            # --- annotations ---
            "product_name": product,
            "mcr_family": extract_mcr_family(product),
            "mcr_subfamily": extract_mcr_subfamily(product),

            # --- taxonomy / source ---
            "organism": src.get("organism"),
            "strain": src.get("strain"),
            "geo_loc_name": src.get("geo_loc_name"),
            "country": src.get("country"),
            "lat_lon": src.get("lat_lon"),
            "collection_date": src.get("collection_date"),
            "isolation_source": src.get("isolation_source"),
            "host": src.get("host"),
            "plasmid": src.get("plasmid"),
            "note": src.get("note"),
            "db_xref": src.get("db_xref"),
            "submitter_seqid": src.get("submitter_seqid"),
            "mol_type": src.get("mol_type"),

            # --- alignment placeholders ---
            "pident": None,
            "qcov": None,

            # --- sequences (uzupełnimy później) ---
            "protein_sequence": None,
            "query_sequence": None,
        })

    df = pd.DataFrame(rows)

    print(f"[INFO] Proteins total: {len(df)}")
    print(f"[INFO] Missing nuccore source: {missing_source}")

    print(f"[INFO] Writing database → {out}")
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(out, index=False)

    print("[DONE] protein database built successfully")


# -----------------------------
if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ipg", required=True, type=Path)
    ap.add_argument("--gbdir", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()

    main(args.ipg, args.gbdir, args.out)
