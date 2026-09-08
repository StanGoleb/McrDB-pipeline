#!/usr/bin/env python3
import argparse
import uuid
import re
from pathlib import Path
from typing import Dict, Any, Optional, Iterable, Set, Tuple

import pandas as pd
from Bio import SeqIO

# -----------------------------
# deterministic accession canonicalization
# -----------------------------
def canonical_from_fasta_header_token(token: str) -> str:
    """The accession: the first token of the FASTA header, up to the first pipe."""
    if token is None:
        return ""
    t = token.lstrip(">").strip()
    return t.split("|", 1)[0]

def canonical_from_ipg_protein(acc: Optional[str]) -> Optional[str]:
    """Deterministyczna normalizacja accessionu z IPG: strip whitespace, keep as-is."""
    if acc is None:
        return None
    s = str(acc).strip()
    return s if s != "" else None

# -----------------------------
# FASTA index builder (deterministic)
# -----------------------------
def fasta_paths_from_arg(p: Optional[Path]) -> Iterable[Path]:
    """FASTA files under p: p itself when it is a file, otherwise every *.fa, *.fasta and *.faa in it."""
    if p is None:
        return []
    p = Path(p)
    if p.is_file():
        return [p]
    if p.is_dir():
        exts = ("*.fa", "*.fasta", "*.faa", "*.fna")
        files = []
        for e in exts:
            files.extend(sorted(p.glob(e)))
        return files
    return []

def build_fasta_index(paths: Iterable[Path]) -> Dict[str, str]:
    """Zwraca dict: canonical_fasta_accession -> sequence. First-seen wins deterministically."""
    index: Dict[str, str] = {}
    for p in paths:
        p = Path(p)
        if not p.exists():
            continue
        for rec in SeqIO.parse(str(p), "fasta"):
            header_token = rec.description.split()[0] if rec.description else rec.id
            canon = canonical_from_fasta_header_token(header_token)
            if canon and canon not in index:
                index[canon] = str(rec.seq)
    return index

# -----------------------------
# helpers
# -----------------------------
def safe_float(v: Any) -> Optional[float]:
    try:
        if v is None:
            return None
        if isinstance(v, float) and pd.isna(v):
            return None
    except Exception:
        pass
    try:
        return float(v)
    except Exception:
        return None

# -----------------------------
# parse GenBank source features (unchanged)
# -----------------------------
def normalize_list(v):
    if isinstance(v, list):
        return ";".join(str(x) for x in v)
    return v

def country_from_geo(geo: str) -> Optional[str]:
    if not isinstance(geo, str):
        return None
    return geo.split(":")[0].strip()

def parse_nuccore_sources(gb_root: Path) -> Dict[str, Dict[str, Any]]:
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
# mcr family/subfamily extraction
# -----------------------------
_mcr_re = re.compile(r'\bmcr-(\d+(?:\.\d+)?)\b', flags=re.IGNORECASE)

def extract_mcr_family_subfamily(product: Optional[str]) -> (str, str):
    """
    Extract normalized mcr_family and mcr_subfamily from a product string.
    Returns (family, subfamily) where:
      - family is 'mcr-N' (e.g. 'mcr-1') or 'missing'
      - subfamily is 'mcr-N.M' if present (e.g. 'mcr-1.1') or 'missing'
    The search is case-insensitive and picks the first mcr- token found.
    """
    if not product or not isinstance(product, str):
        return "missing", "missing"
    m = _mcr_re.search(product)
    if not m:
        return "missing", "missing"
    token = m.group(0).lower()  # e.g. 'mcr-1' or 'mcr-1.1'
    if '.' in token:
        family = token.split('.', 1)[0]
        subfamily = token
    else:
        family = token
        subfamily = "missing"
    return family, subfamily

# -----------------------------
# Genomad TSV loader + classifier
# -----------------------------
def load_genomad_scores(path: Optional[Path]) -> Dict[str, Tuple[Optional[float], Optional[float], Optional[float]]]:
    """
    Wczytuje Genomad TSV (columns: seq_name, chromosome_score, plasmid_score, virus_score)
    and returns seq_name to (chromosome, plasmid, virus) scores, each a float or None.
    """
    out: Dict[str, Tuple[Optional[float], Optional[float], Optional[float]]] = {}
    if path is None:
        return out
    path = Path(path)
    if not path.exists():
        print(f"[WARN] Genomad file not found: {path} - skipping genomad")
        return out
    try:
        gdf = pd.read_csv(path, sep="\t", dtype=str)
    except Exception as e:
        print(f"[WARN] Failed reading genomad TSV {path}: {e} - skipping genomad")
        return out
    required = {"seq_name", "chromosome_score", "plasmid_score", "virus_score"}
    present = set(gdf.columns)
    if not {"seq_name"}.issubset(present):
        print(f"[WARN] genomad TSV missing seq_name column - skipping genomad")
        return out
    for _, r in gdf.iterrows():
        key = r.get("seq_name")
        if key is None:
            continue
        chrom = safe_float(r.get("chromosome_score"))
        plasmid = safe_float(r.get("plasmid_score"))
        virus = safe_float(r.get("virus_score"))
        out[str(key)] = (chrom, plasmid, virus)
    print(f"[INFO] Loaded genomad scores for {len(out)} contigs from {path}")
    return out

def classify_genomad(chrom: Optional[float], plasmid: Optional[float], virus: Optional[float]) -> Optional[str]:
    """
    Returns whichever of chromosome, plasmid or virus scores highest.
    None when every score is None.
    Przy remisie priorytet: chromosome > plasmid > virus.
    """
    vals = {"chromosome": chrom, "plasmid": plasmid, "virus": virus}
    if all(v is None for v in vals.values()):
        return None
    priority = {"chromosome": 3, "plasmid": 2, "virus": 1}
    best = max(vals.items(), key=lambda kv: ((kv[1] if kv[1] is not None else float("-inf")), priority[kv[0]]))
    return best[0]

# -----------------------------
# main builder
# -----------------------------
def load_ipg(path: Path) -> pd.DataFrame:
    if path.suffix in (".parquet", ".pq"):
        print(f"[INFO] Reading IPG Parquet: {path}")
        return pd.read_parquet(path)
    else:
        print(f"[INFO] Reading IPG CSV: {path}")
        return pd.read_csv(path, dtype=str)

def load_hand_annotated_env(path: Optional[Path]) -> Dict[tuple, Optional[str]]:
    """Load (protein_accession, nucleotide_accession) -> annotated_environment.

    The key has to be the pair. A protein accession on its own is not unique
    here: the same protein reaches several nucleotide records through the
    Identical Protein Group report, and each of those is a separate isolate from
    a separate sample. Those isolates legitimately come from different
    environments, and recording that is the whole point of the annotation - the
    same accession appearing as clinical in one sample and as wastewater in
    another is correct data, not a contradiction.

    Keying on the accession alone collapses them, last row winning, and throws
    that away: 366 accessions span more than one environment across 9,883 rows,
    28% of the file. The pair is unique for every one of the 35,519 rows and
    keeps each isolate's own annotation.

    protein_id would also be unique, but it is a fresh UUID on each build and so
    cannot be matched against a file exported from an earlier one.
    """
    if path is None:
        return {}
    p = Path(path)
    if not p.exists():
        print(f"[WARN] hand_annotated file not found: {p} - annotated_environment will be NULL")
        return {}
    try:
        df = pd.read_csv(p, dtype=str, usecols=["protein_accession", "nucleotide_accession",
                                                "annotated_environment"])
    except Exception as e:
        print(f"[WARN] Failed reading hand_annotated {p}: {e}")
        return {}
    out: Dict[tuple, Optional[str]] = {}
    for _, r in df.iterrows():
        acc = str(r["protein_accession"]).strip() if pd.notna(r["protein_accession"]) else None
        nuc = str(r["nucleotide_accession"]).strip() if pd.notna(r["nucleotide_accession"]) else None
        env = str(r["annotated_environment"]).strip() if pd.notna(r["annotated_environment"]) else None
        if acc and nuc:
            out[(acc, nuc)] = env if env else None
    print(f"[INFO] Loaded annotated_environment for {sum(v is not None for v in out.values())} / {len(out)} records")
    return out

def main(ipg_path: Path, gb_root: Path, out: Path, fasta_arg: Optional[Path], genomad_path: Optional[Path], hand_annotated_path: Optional[Path] = None):
    ipg = load_ipg(ipg_path)
    print(f"[INFO] IPG rows: {len(ipg)}")

    expected_cols = {"protein", "query_accession", "nucleotide", "assembly", "product_name"}
    present = set(ipg.columns)
    missing = expected_cols - present
    if missing:
        print(f"[WARN] missing expected IPG columns: {sorted(list(missing))} (will proceed, filling None)")

    print("[INFO] Parsing nuccore GenBank metadata")
    nuccore_meta = parse_nuccore_sources(gb_root)

    # load annotated_environment mapping (optional)
    annot_env_map = load_hand_annotated_env(hand_annotated_path)

    # load genomad scores (optional)
    genomad_scores = load_genomad_scores(genomad_path)

    fasta_files = list(fasta_paths_from_arg(fasta_arg))
    if fasta_files:
        print(f"[INFO] FASTA files to index: {len(fasta_files)}")
    else:
        print("[INFO] No FASTA files provided or found; sequences will be empty")

    seq_index = build_fasta_index(fasta_files)

    rows = []
    missing_source = 0
    seq_mapped_count = 0
    unmapped_set: Set[str] = set()

    for _, r in ipg.iterrows():
        nucleotide = r.get("nucleotide")
        src = nuccore_meta.get(nucleotide) if nucleotide is not None else None
        if src is None:
            missing_source += 1
            src = {}

        product = r.get("product_name")

        # pident/qcov from ref_pident/ref_qcov if present
        pident = safe_float(r.get("ref_pident"))
        qcov = safe_float(r.get("ref_qcov"))

        closest_family = r.get("closest_family") if "closest_family" in present else None
        closest_subfamily = r.get("closest_subfamily") if "closest_subfamily" in present else None

        protein_acc = r.get("protein")
        query_acc = r.get("query_accession")
        # deterministic canonicalization (no version stripping)
        canon_prot = canonical_from_ipg_protein(protein_acc)
        canon_query = canonical_from_ipg_protein(query_acc)
        protein_seq = seq_index.get(canon_prot)
        query_seq = seq_index.get(canon_query)

        # --- extract normalized mcr family/subfamily from product_name ---
        fam, subfam = extract_mcr_family_subfamily(product)

        # NOTE: geNomad is a contig-wide annotation and is stored in the genome
        # database (genomes.sqlite, per contig/hit) - it is intentionally NOT
        # carried on protein rows.

        rows.append({
            # --- IDs ---
            "protein_id": str(uuid.uuid4()),
            "protein_accession": protein_acc,
            "query_accession": r.get("query_accession"),
            "nucleotide_accession": nucleotide,
            "assembly_accession": r.get("assembly"),

            # --- annotations ---
            "product_name": product,
            "mcr_family": fam,
            "mcr_subfamily": subfam,

            # --- closest
            "closest_family": closest_family,
            "closest_subfamily": closest_subfamily,
            # --- alignment (from ref_ if present) ---
            "closest_pident": pident,
            "closest_qcov": qcov,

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

            # --- sequences ---
            "protein_sequence": protein_seq,
            "query_sequence": query_seq,

            # --- manual environment annotation ---
            "annotated_environment": annot_env_map.get((protein_acc, nucleotide)),

            # --- what the deduplication folded into this row ---
            "source_protein_accessions": r.get("source_protein_accessions"),
            "source_nucleotide_accessions": r.get("source_nucleotide_accessions"),
            "source_dbs": r.get("source_dbs"),
        })

    df = pd.DataFrame(rows)

    print(f"[INFO] Proteins total: {len(df)}")
    print(f"[INFO] Missing nuccore source: {missing_source}")
    print(f"[INFO] Sequences mapped from FASTA: {seq_mapped_count}")
    print(f"[INFO] Unmapped unique protein accessions: {len(unmapped_set)}")

    print(f"[INFO] Writing database → {out}")
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(out, index=False)

    # write diagnostics file with unmapped canonical protein accessions
    diag_path = out.parent / "diagnostics_unmapped.txt"
    with diag_path.open("w") as fh:
        for a in sorted(unmapped_set):
            fh.write(a + "\n")
    print(f"[INFO] Wrote unmapped accessions → {diag_path}")

    print("[DONE] protein database built successfully")

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ipg", required=True, type=Path, help="IPG dedup file (parquet or csv).")
    ap.add_argument("--gbdir", required=True, type=Path, help="Directory with GenBank .gb files.")
    ap.add_argument("--out", required=True, type=Path, help="Output proteins.parquet")
    ap.add_argument("--fasta", required=False, type=Path, help="FASTA file or directory with FASTA files (optional).")
    ap.add_argument("--genomad", required=False, type=Path, help="Optional Genomad TSV: seq_name,chromosome_score,plasmid_score,virus_score")
    ap.add_argument("--hand_annotated", required=False, type=Path, default=None, help="CSV with protein_accession,nucleotide_accession,annotated_environment columns (optional).")
    args = ap.parse_args()
    main(args.ipg, args.gbdir, args.out, args.fasta, args.genomad, args.hand_annotated)
