#!/usr/bin/env python3
import argparse
import json
from pathlib import Path
import pandas as pd


def build_map_counts(df: pd.DataFrame) -> dict:
    """
    country -> family -> subfamily -> count
    """
    df = df.copy()

    # normalizacja country
    df["country"] = df["country"].fillna("missing")

    grouped = (
        df.groupby(["country", "mcr_family", "mcr_subfamily"])
        .size()
        .reset_index(name="count")
    )

    out = {}
    for _, r in grouped.iterrows():
        country = r["country"]
        family = r["mcr_family"]
        subfamily = r["mcr_subfamily"]
        count = int(r["count"])

        out.setdefault(country, {}) \
           .setdefault(family, {})[subfamily] = count

    return out


def build_family_index(df: pd.DataFrame) -> dict:
    """
    family -> subfamily -> list[{protein_id, pident, qcov}]
    """
    out = {}

    for _, r in df.iterrows():
        fam = r["mcr_family"]
        sub = r["mcr_subfamily"]

        out.setdefault(fam, {}).setdefault(sub, []).append({
            "protein_id": r["protein_id"],
            "pident": r["pident"],
            "qcov": r["qcov"],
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
    print("[INFO] Building family_index.json")
    family_index = build_family_index(df)

    fam_path = outdir / "family_index.json"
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
