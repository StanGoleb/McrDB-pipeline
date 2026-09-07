#!/usr/bin/env python3
"""
Assign closest_family/closest_subfamily using MMSEQS results (query -> subject logic).
Additionally: for any chosen hit with pident >= 90%, fetch the query and subject sequences
from provided FASTA files and if the sequences are exactly identical (char-by-char, same length)
overwrite pident -> 100.0 before writing outputs.

Usage:
python3 jobs/add_closest_ref_mmseqs.py \
  --ipg data/ipg/dedup/ipg_dedup.parquet \
  --mmseq data/results/AllVs116/mmseqsAllVs116_2.m8 \
  --fasta data/results/AllVs116/filtered_proteins.fasta data/results/AllVs116/ref116_proteins.fasta \
  --out data/ipg/meta/ipg_dedup_closest_ref.csv \
  --summary data/ipg/meta/closest_ref_summary.csv \
  --missing data/ipg/meta/queries_missing_in_mmseqs.txt
"""
from pathlib import Path
import argparse
import csv
import json
import pandas as pd
import re

SUBFAM_RE = re.compile(r"(mcr-\d+\.\d+)", re.IGNORECASE)
FAM_RE = re.compile(r"(mcr-\d+)", re.IGNORECASE)


def norm_pref(s: str) -> str:
    if s is None:
        return ""
    s = str(s).strip()
    if (s.startswith('"') and s.endswith('"')) or (s.startswith("'") and s.endswith("'")):
        s = s[1:-1].strip()
    return s.split("|")[0].strip()


def extract_subfamily(product: str) -> str:
    if not isinstance(product, str):
        return ""
    m = SUBFAM_RE.search(product)
    return m.group(1).lower() if m else ""


def extract_family(product: str, sub: str = "") -> str:
    if sub and sub.lower() != "missing":
        return sub.split(".")[0]
    if not isinstance(product, str):
        return ""
    m = FAM_RE.search(product)
    return m.group(1).lower() if m else ""


def load_mmseqs_best_by_query(mmseq_path: Path):
    """
    Parse mmseqs m8-like file (query,target,pident,alnlen,...,qlen,tlen optional)
    Return dict: query_norm -> (best_subject_norm, best_pident, alnlen, qlen, bits)
    Choose best by pident, tie-break by bits and alnlen.
    """
    best = {}
    if not mmseq_path.exists():
        return best
    with mmseq_path.open() as fh:
        rdr = csv.reader(fh, delimiter='\t')
        for cols in rdr:
            if len(cols) < 4:
                continue
            q_raw, s_raw = cols[0], cols[1]
            try:
                pident = float(cols[2])
            except Exception:
                continue
            try:
                alnlen = int(float(cols[3]))
            except Exception:
                alnlen = None
            bits = None
            if len(cols) > 9:
                try:
                    bits = float(cols[9])
                except Exception:
                    bits = None
            qlen = None
            if len(cols) > 10:
                try:
                    qlen = int(float(cols[10]))
                except Exception:
                    qlen = None
            q = norm_pref(q_raw)
            s = norm_pref(s_raw)
            if not q or not s:
                continue
            cur = best.get(q)
            cand = (s, pident, alnlen, qlen, bits if bits is not None else 0.0)
            if cur is None:
                best[q] = cand
            else:
                _, cur_pid, cur_aln, _, cur_bits = cur
                # prefer higher pident, then bits, then alnlen
                if (pident > cur_pid) or (pident == cur_pid and (bits or 0.0) > (cur_bits or 0.0)) or (pident == cur_pid and (bits or 0.0) == (cur_bits or 0.0) and (alnlen or 0) > (cur_aln or 0)):
                    best[q] = cand
    return best


def load_fasta_full(paths):
    """
    Load FASTA(s). Return:
      - full_map: dict full_header_token -> seq (first occurrence)
      - pref_map: dict prefix -> first seq found for that prefix
    We use prefix -> seq as fallback; prefer exact full-header lookup where possible.
    """
    full_map = {}
    pref_map = {}
    for p in paths:
        p = Path(p)
        if not p.exists():
            continue
        hdr = None
        seq_parts = []
        with p.open() as fh:
            for ln in fh:
                ln = ln.rstrip("\n")
                if not ln:
                    continue
                if ln.startswith(">"):
                    if hdr is not None:
                        seq = "".join(seq_parts)
                        full_map[hdr] = seq
                        pref = norm_pref(hdr)
                        if pref not in pref_map:
                            pref_map[pref] = seq
                    hdr = ln[1:].split()[0]
                    seq_parts = []
                else:
                    seq_parts.append(ln.strip())
            if hdr is not None:
                seq = "".join(seq_parts)
                full_map[hdr] = seq
                pref = norm_pref(hdr)
                if pref not in pref_map:
                    pref_map[pref] = seq
    return full_map, pref_map


def main(ipg_csv: Path, mmseq_path: Path, fasta_paths: list[Path], out_csv: Path, summary_csv: Path, missing_file: Path):
    if str(ipg_csv).endswith(".parquet"):
        ipg = pd.read_parquet(ipg_csv)
        # match read_csv(dtype=str): every value a string, every missing value missing
        for col in ipg.columns:
            ipg[col] = ipg[col].astype(object).map(lambda v: None if pd.isna(v) else str(v))
    else:
        ipg = pd.read_csv(ipg_csv, dtype=str)
    for c in ("protein", "product_name"):
        if c not in ipg.columns:
            raise SystemExit(f"ipg CSV must contain column: {c}")

    ipg = ipg.copy()
    ipg["protein_n"] = ipg["protein"].fillna("").astype(str).map(norm_pref)
    ipg["mcr_subfamily"] = ipg["product_name"].apply(extract_subfamily).replace("", "missing")
    ipg["mcr_family"] = ipg.apply(lambda r: extract_family(r.get("product_name", ""), r.get("mcr_subfamily", "")), axis=1).replace("", "missing")

    # The family of a reference protein is read from its own record: the
    # references are themselves nr proteins, so their product name is in this
    # table. Accessions the deduplication folded into a row are indexed too --
    # they denote the same protein, and without them a reference whose row was
    # collapsed would have no family to give.
    prot_to_info = {}

    def register(accession, candidate):
        if not accession:
            return
        cur = prot_to_info.get(accession)
        if cur is None or (not cur.get("mcr_subfamily") and candidate.get("mcr_subfamily")):
            prot_to_info[accession] = candidate

    has_xref = "source_protein_accessions" in ipg.columns
    for _, r in ipg.iterrows():
        candidate = {
            "mcr_subfamily": None if (r.get("mcr_subfamily") or "").lower() == "missing" else (r.get("mcr_subfamily") or ""),
            "mcr_family": None if (r.get("mcr_family") or "").lower() == "missing" else (r.get("mcr_family") or ""),
        }
        register(r["protein_n"], candidate)
        if has_xref and r.get("source_protein_accessions"):
            try:
                for acc in json.loads(r["source_protein_accessions"]):
                    register(norm_pref(acc), candidate)
            except (ValueError, TypeError):
                pass

    # load mmseqs best hits per query
    best_by_q = load_mmseqs_best_by_query(mmseq_path)

    # load FASTA sequences (full and pref)
    fasta_full_map, fasta_pref_map = load_fasta_full(fasta_paths or [])
    # also build separate ref-pref map and all-pref map if two files provided:
    # heuristic: first fasta in list is query/all sequences, second (if present) is ref116
    fasta_all_pref = {}
    fasta_ref_pref = {}
    fasta_all_full = {}
    fasta_ref_full = {}
    if fasta_paths:
        # load first as query/all
        fa_all = [fasta_paths[0]]
        fasta_all_full, fasta_all_pref = load_fasta_full(fa_all)
    if len(fasta_paths) >= 2:
        fa_ref = [fasta_paths[1]]
        fasta_ref_full, fasta_ref_pref = load_fasta_full(fa_ref)
    else:
        # if only one fasta provided assume it contains both query and ref sequences
        fasta_all_full = fasta_full_map
        fasta_all_pref = fasta_pref_map
        fasta_ref_full = fasta_full_map
        fasta_ref_pref = fasta_pref_map

    # prepare output cols
    ipg["closest_family"] = "missing"
    ipg["closest_subfamily"] = "missing"
    ipg["ref_pident"] = ""
    ipg["ref_qcov"] = ""

    missing = []
    assigned = 0
    subj_not_in_ipg = set()

    for idx, row in ipg.iterrows():
        q = row["protein_n"]
        if not q:
            missing.append("")
            continue
        best = best_by_q.get(q)
        if not best:
            missing.append(q)
            continue
        subj, pident, alnlen, qlen, bits = best

        # If pident is >= 90% then try char-by-char comparison and if sequences are exactly identical
        # (same length and same characters) overwrite pident -> 100.0
        try:
            pid_val = float(pident) if pident is not None else None
        except Exception:
            pid_val = None

        if pid_val is not None and pid_val >= 90.0:
            # fetch query seq (prefer exact full header lookup in fasta_all_full keyed by q if present,
            # else use pref map)
            seq_q = None
            # exact-full-header keys in mmseqs may include extra tokens; try possible keys:
            # but we only stored fasta_full_map keyed by header token, not by mmseqs full string.
            # Use prefix map as robust approach:
            seq_q = fasta_all_pref.get(q)
            seq_s = fasta_ref_pref.get(subj)
            # if full lookup possible, prefer it
            # (the mmseqs best_by_q doesn't preserve full header token; use prefix maps)
            if seq_q and seq_s and len(seq_q) == len(seq_s) and seq_q == seq_s:
                pident = 100.0
                pid_val = 100.0

        info = prot_to_info.get(subj)
        if not info:
            subj_not_in_ipg.add(subj)
            missing.append(q)
            continue
        fam = info.get("mcr_family") or "missing"
        subf = info.get("mcr_subfamily") or "missing"
        ipg.at[idx, "closest_family"] = fam
        ipg.at[idx, "closest_subfamily"] = subf
        ipg.at[idx, "ref_pident"] = f"{float(pident):.3f}" if pident is not None else ""
        # compute qcov = alnlen / qlen *100 when qlen available (prefer qlen from mmseqs)
        qcov = ""
        if alnlen is not None:
            denom = qlen if qlen else (len(fasta_all_pref.get(q)) if fasta_all_pref.get(q) else None)
            if denom:
                try:
                    qcov_val = float(alnlen) / float(denom) * 100.0
                    qcov = f"{qcov_val:.3f}"
                except Exception:
                    qcov = ""
        ipg.at[idx, "ref_qcov"] = qcov
        assigned += 1

    # drop helpers if present
    for c in ("protein_n", "mcr_subfamily", "mcr_family"):
        if c in ipg.columns:
            ipg = ipg.drop(columns=[c])

    out_csv.parent.mkdir(parents=True, exist_ok=True)
    ipg.to_csv(out_csv, index=False)

    missing_unique = sorted({m for m in missing if m})
    if missing_file:
        missing_file.parent.mkdir(parents=True, exist_ok=True)
        with missing_file.open("w") as fh:
            for q in missing_unique:
                fh.write(q + "\n")

    counts = {
        "mmseqs_query_assigned": int(assigned),
        "subjects_not_in_ipg": int(len(subj_not_in_ipg)),
        "queries_missing_in_mmseqs": int(len(missing_unique)),
    }
    pd.DataFrame([counts]).T.reset_index().rename(columns={"index": "status", 0: "count"}).to_csv(summary_csv, index=False)
    print(f"Done. assigned={assigned}, subj_not_in_ipg={len(subj_not_in_ipg)}, queries_missing={len(missing_unique)}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ipg", required=True, type=Path)
    ap.add_argument("--mmseq", required=True, type=Path)
    ap.add_argument("--fasta", required=False, type=Path, nargs="*", help="optional FASTA(s): first=all queries, second=refs")
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--summary", required=True, type=Path)
    ap.add_argument("--missing", required=True, type=Path)
    args = ap.parse_args()
    main(args.ipg, args.mmseq, args.fasta or [], args.out, args.summary, args.missing)
