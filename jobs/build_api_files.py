#!/usr/bin/env python3
import argparse
import json
from pathlib import Path
from typing import Dict, Any, Optional

import pandas as pd


def safe_float(v: Any) -> Optional[float]:
    try:
        if pd.isna(v):
            return None
    except Exception:
        pass
    try:
        return None if v is None else float(v)
    except Exception:
        return None


def build_map_counts(df: pd.DataFrame) -> dict:
    df = df.copy()
    df["country"] = df["country"].fillna("missing")
    df["__family"] = df.get("closest_family")
    df["__family"] = df["__family"].fillna(df.get("mcr_family"))
    df["__family"] = df["__family"].fillna("missing")
    df["__subfamily"] = df.get("closest_subfamily")
    df["__subfamily"] = df["__subfamily"].fillna(df.get("mcr_subfamily"))
    df["__subfamily"] = df["__subfamily"].fillna("missing")

    grouped = (
        df.groupby(["country", "__family", "__subfamily"])
        .size()
        .reset_index(name="count")
    )

    out: Dict[str, Dict[str, Dict[str, int]]] = {}
    for _, r in grouped.iterrows():
        country = r["country"]
        family = r["__family"]
        subfamily = r["__subfamily"]
        count = int(r["count"])
        out.setdefault(country, {}) \
           .setdefault(family, {})[subfamily] = count
    return out


def build_family_index(df: pd.DataFrame) -> dict:
    out: Dict[str, Dict[str, list]] = {}
    df = df.copy()
    df["__family"] = df.get("closest_family").fillna(df.get("mcr_family")).fillna("missing")
    df["__subfamily"] = df.get("closest_subfamily").fillna(df.get("mcr_subfamily")).fillna("missing")

    for _, r in df.iterrows():
        fam = r["__family"]
        sub = r["__subfamily"]
        pident = safe_float(r.get("pident"))
        qcov = safe_float(r.get("qcov"))
        out.setdefault(fam, {}).setdefault(sub, []).append({
            "protein_id": r.get("protein_id"),
            "pident": pident,
            "qcov": qcov,
        })
    return out


def main(proteins_path: Path, outdir: Path):
    print("[INFO] Reading proteins.parquet")
    df = pd.read_parquet(proteins_path)
    print(f"[INFO] Proteins loaded: {len(df)}")

    outdir.mkdir(parents=True, exist_ok=True)

    # -------- map_counts.json --------
    print("[INFO] Building map_counts.json")
    map_counts = build_map_counts(df)
    map_path = outdir / "map_counts.json"
    with map_path.open("w") as f:
        json.dump(map_counts, f, indent=2)
    print(f"[OK] Written {map_path}")

    # -------- family_index.json --------
    print("[INFO] Building family_index.json (keys: closest_family/closest_subfamily with fallbacks)")
    family_index = build_family_index(df)
    fam_path = outdir / "search_index.json"
    with fam_path.open("w") as f:
        json.dump(family_index, f, indent=2)
    print(f"[OK] Written {fam_path}")

    print("[DONE] API files built successfully")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--proteins", required=True, type=Path)
    ap.add_argument("--outdir", required=True, type=Path)
    args = ap.parse_args()
    main(args.proteins, args.outdir)
