#!/usr/bin/env python3
import os
"""
extract_mcr_flanks_wcandidates.py (upgraded)

- Input:
    data/ipg/dedup/ipg_dedup_v5.parquet (IPG candidates)
    data/assemblies_3101/parsed/cds_features.parquet (CDS table)
    data/assemblies_3101/parsed/nuccore_contigs.fna (contig FASTA)
- Outputs:
    data/assemblies_3101/parsed/cds_features_annotated.parquet  (+ .csv)
    data/results/flanks/candidates_flanks_nt.fna
    data/results/flanks/candidates_flanks_meta.csv
    data/results/flanks/candidates_missing_ids.txt
"""
from pathlib import Path
from datetime import datetime
import re
import sys
import pandas as pd
from Bio import SeqIO
from collections import Counter

ROOT = Path(os.environ["MCRDB_ROOT"])

# Inputs
IPG_PARQ = ROOT / "data" / "ipg" / "dedup" / "ipg_dedup_v5.parquet"
CDS_PARQ = ROOT / "data" / "assemblies_3101" / "parsed" / "cds_features.parquet"
SEQ_PATH = ROOT / "data" / "assemblies_3101" / "parsed" / "nuccore_contigs.fna"

# Outputs
OUT_DIR = ROOT / "data" / "results" / "flanks"
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT_FASTA = OUT_DIR / "candidates_flanks_nt.fna"
OUT_META  = OUT_DIR / "candidates_flanks_meta.csv"
OUT_MISSING = OUT_DIR / "candidates_missing_ids.txt"

ANNOTATED_CDS_PARQ = CDS_PARQ.with_name("cds_features_annotated.parquet")
ANNOTATED_CDS_CSV  = CDS_PARQ.with_name("cds_features_annotated.csv")

LOGFILE = ROOT / "logs" / "extract_candidate_flanks.log"
FLANK = int(os.environ.get("FLANK_BP", "10000"))
RE_MCR = re.compile(r"\bmcr[-\d]*", flags=re.IGNORECASE)

def log(msg: str):
    ts = datetime.now().strftime("[%Y-%m-%d %H:%M:%S]")
    line = f"{ts} {msg}"
    print(line, flush=True)
    with open(LOGFILE, "a") as f:
        f.write(line + "\n")

def strip_ver(x: str) -> str:
    x = str(x)
    return x.split(".", 1)[0] if "." in x else x

def main():
    # sanity
    if not IPG_PARQ.exists():
        log(f"[FATAL] IPG file not found: {IPG_PARQ}")
        sys.exit(2)
    if not CDS_PARQ.exists():
        log(f"[FATAL] CDS file not found: {CDS_PARQ}")
        sys.exit(2)
    if not SEQ_PATH.exists():
        log(f"[WARN] contig FASTA not found: {SEQ_PATH} (flank FASTA generation will fail)")

    log(f"[INIT] Loading IPG candidates: {IPG_PARQ}")
    ipg = pd.read_parquet(IPG_PARQ)
    log(f"[INFO] IPG rows: {len(ipg):,}")

    # normalize ipg columns
    if "protein" not in ipg.columns and "protein_id" not in ipg.columns:
        log("[FATAL] IPG parquet lacks 'protein'/'protein_id' column")
        sys.exit(1)
    if "nucleotide" not in ipg.columns:
        log("[FATAL] IPG parquet lacks 'nucleotide' column")
        sys.exit(1)
    ipg = ipg.copy()
    ipg["protein_acc"] = ipg.get("protein", ipg.get("protein_id"))
    ipg["nuc_core"] = ipg["nucleotide"].astype(str).map(strip_ver)

    log(f"[INIT] Loading CDS: {CDS_PARQ}")
    cds = pd.read_parquet(CDS_PARQ)
    log(f"[INFO] CDS rows: {len(cds):,}, columns: {list(cds.columns)}")

    # normalize cds and compute gene_idx
    cds = cds.copy()
    cds["nuc_core"] = cds["nucleotide"].astype(str).map(strip_ver)
    cds["start"] = cds["start"].astype(int)
    cds["end"]   = cds["end"].astype(int)

    log("[STEP] Sorting CDS and computing gene_idx")
    cds_sorted = cds.sort_values(["nuc_core", "start"]).reset_index(drop=True)
    cds_sorted["gene_idx"] = cds_sorted.groupby("nuc_core").cumcount()

    # mark MCR by product text
    cds_sorted["product"] = cds_sorted["product"].fillna("").astype(str)
    cds_sorted["is_mcr_product"] = cds_sorted["product"].str.contains(RE_MCR)

    # build IPG lookup
    log("[STEP] Building IPG lookup sets")
    ipg_pairs = list(zip(ipg["nuc_core"].astype(str), ipg["protein_acc"].astype(str)))
    ipg_pair_counter = Counter(ipg_pairs)
    ipg_proteins = set(ipg["protein_acc"].astype(str))

    # annotate cds rows with ipg match counts/flags
    log("[STEP] Annotating CDS rows with IPG matches")
    cds_keys = list(zip(cds_sorted["nuc_core"].astype(str), cds_sorted["protein_id"].astype(str)))
    cds_sorted["ipg_match_count"] = [ipg_pair_counter.get(k, 0) for k in cds_keys]
    cds_sorted["is_ipg_local"] = cds_sorted["ipg_match_count"] > 0
    cds_sorted["is_ipg_global"] = (~cds_sorted["is_ipg_local"]) & cds_sorted["protein_id"].astype(str).isin(ipg_proteins)

    # write annotated CDS
    log(f"[SAVE] Writing annotated CDS to {ANNOTATED_CDS_PARQ} and CSV")
    cds_sorted.to_parquet(ANNOTATED_CDS_PARQ, index=False)
    cds_sorted.to_csv(ANNOTATED_CDS_CSV, index=False)

    # prepare contig sequences (strip ver)
    seqs = {}
    if SEQ_PATH.exists():
        log(f"[STEP] Loading contig FASTA: {SEQ_PATH}")
        seqs = {rec.id.split(".")[0]: rec.seq for rec in SeqIO.parse(str(SEQ_PATH), "fasta")}
        log(f"[INFO] loaded {len(seqs):,} contig sequences")
    else:
        log("[WARN] contig FASTA missing; flanks will be skipped")

    # generate flanks for each IPG row (use nuc_core to map to contig)
    log("[STEP] Generating flanks for IPG candidates")
    missing = []
    flank_meta = []
    wrote = 0
    with open(OUT_FASTA, "w") as out_f:
        for i, row in ipg.iterrows():
            prot = str(row["protein_acc"])
            nuc_full = row["nucleotide"]
            nuc_core = strip_ver(nuc_full)
            # find matching CDS row on same contig
            matched = cds_sorted[(cds_sorted["nuc_core"] == nuc_core) & (cds_sorted["protein_id"].astype(str) == prot)]
            if matched.empty:
                # fallback: try global protein match (take first occurrence)
                matched = cds_sorted[cds_sorted["protein_id"].astype(str) == prot]
                if matched.empty:
                    missing.append((i, prot, nuc_full))
                    continue
                # we'll proceed with first global match
            # iterate possible matches (could be multiple copies)
            for _, m in matched.iterrows():
                contig = m["nuc_core"]
                contig_seq = seqs.get(contig)
                if contig_seq is None:
                    # no sequence available
                    missing.append((i, prot, nuc_full))
                    continue
                s = int(m["start"])
                e = int(m["end"])
                flank_start = max(0, s - FLANK)
                flank_end = min(len(contig_seq), e + FLANK)
                subseq = contig_seq[flank_start:flank_end]
                hdr = f"{contig}|{prot}|{s}-{e}|flank"
                out_f.write(f">{hdr}\n")
                seqs_str = str(subseq)
                for j in range(0, len(seqs_str), 60):
                    out_f.write(seqs_str[j:j+60] + "\n")
                flank_meta.append({
                    "nucleotide": nuc_full,
                    "nuc_core": contig,
                    "protein": prot,
                    "start": s,
                    "end": e,
                    "flank_start": flank_start,
                    "flank_end": flank_end,
                    "flank_len": int(flank_end - flank_start),
                })
                wrote += 1

    # save meta and missing
    meta_df = pd.DataFrame(flank_meta)
    meta_df.to_csv(OUT_META, index=False)
    log(f"[OK] Wrote {wrote} flank records to {OUT_FASTA} and meta {OUT_META}")
    log(f"[INFO] Missing anchors count: {len(missing)} -> {OUT_MISSING}")
    with open(OUT_MISSING, "w") as mh:
        for rec in missing:
            mh.write("\t".join(map(str, rec)) + "\n")

    log("[DONE] extract_mcr_flanks_wcandidates completed.")

if __name__ == "__main__":
    main()
