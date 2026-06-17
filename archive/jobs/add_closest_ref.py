#!/usr/bin/env python3
"""
Assign closest_family/closest_subfamily using MMSEQS and compute ref_qcov from FASTA lengths.

Outputs CSV with all original columns plus:
 - closest_family
 - closest_subfamily
 - ref_pident
 - ref_qcov

Also writes:
 - summary CSV (--summary)
 - list of queries not found in MMSEQS (--missing)

Usage example:
python3 jobs/add_closest_ref.py \
  --ipg data/ipg/meta/ipg_dedup_v5_w_meta.csv \
  --mmseq data/mmseqs/raw/mmsseqBestResults-23_06.m8 \
  --fasta data/results/AllVs116/ref116_proteins.fasta data/results/AllVs116/filtered_proteins.fasta \
  --out data/ipg/meta/ipg_dedup_v5_w_meta2.csv \
  --summary data/ipg/meta/closest_ref_summary.csv \
  --missing data/ipg/meta/queries_missing_in_mmseqs.txt
"""
from pathlib import Path
import argparse
import re
import pandas as pd

SUBFAM_RE = re.compile(r"(mcr-\d+\.\d+)", re.IGNORECASE)
FAM_RE = re.compile(r"(mcr-\d+)", re.IGNORECASE)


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


def norm_pref(s: str) -> str:
    if pd.isna(s):
        return ""
    s = str(s).strip()
    if (s.startswith('"') and s.endswith('"')) or (s.startswith("'") and s.endswith("'")):
        s = s[1:-1].strip()
    return s.split("|")[0].strip()


def load_mmseq_best_by_subject(mmseq_path: Path) -> dict:
    """
    Parse MMSEQS m8-like file and return for each subject (normalized) the
    query accession with the highest pident observed and alignment length and optional qlen:
      { subject_norm: (best_query_norm, best_pident, best_alnlen, best_qlen_or_None) }
    Expect at least: qseqid sseqid pident alnlen ...
    If qlen present (col index >=12) it will be captured for optional qcov fallback.
    """
    best = {}
    with mmseq_path.open() as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            cols = line.split("\t")
            if len(cols) < 4:
                continue
            q_raw, s_raw, pident_s, alnlen_s = cols[0], cols[1], cols[2], cols[3]
            try:
                pident = float(pident_s)
            except Exception:
                continue
            try:
                alnlen = int(float(alnlen_s))
            except Exception:
                alnlen = None
            q = norm_pref(q_raw)
            s = norm_pref(s_raw)
            if not s or not q:
                continue
            qlen = None
            if len(cols) >= 13:
                try:
                    qlen = int(float(cols[12]))
                except Exception:
                    qlen = None
            cur = best.get(s)
            if cur is None or pident > cur[1]:
                best[s] = (q, pident, alnlen, qlen)
    return best


def load_fasta_lengths(fasta_paths):
    """
    Return dict accession_prefix -> seq_length.
    Accepts multiple fasta paths; later files do not override earlier ones.
    """
    lengths = {}
    for p in fasta_paths:
        p = Path(p)
        if not p.exists():
            continue
        acc = None
        L = 0
        with p.open("r") as fh:
            for line in fh:
                line = line.rstrip("\n")
                if not line:
                    continue
                if line.startswith(">"):
                    if acc:
                        if acc not in lengths:
                            lengths[acc] = L
                    header = line[1:].split()[0]
                    acc = norm_pref(header)
                    L = 0
                else:
                    L += len(line.strip())
            if acc:
                if acc not in lengths:
                    lengths[acc] = L
    return lengths


def main(ipg_csv: Path, mmseq_path: Path, fasta_paths: list[Path], out_csv: Path, summary_csv: Path, missing_file: Path):
    print(f"[INFO] Reading IPG CSV: {ipg_csv}")
    ipg = pd.read_csv(ipg_csv, dtype=str)
    for c in ("query_accession", "protein", "product_name"):
        if c not in ipg.columns:
            raise SystemExit(f"ipg CSV must contain column: {c}")

    ipg = ipg.copy()
    ipg["query_n"] = ipg["query_accession"].fillna("").astype(str).map(norm_pref)
    ipg["protein_n"] = ipg["protein"].fillna("").astype(str).map(norm_pref)
    ipg["mcr_subfamily"] = ipg["product_name"].apply(extract_subfamily).replace("", "missing")
    ipg["mcr_family"] = ipg.apply(lambda r: extract_family(r.get("product_name", ""), r.get("mcr_subfamily", "")), axis=1)
    ipg["mcr_family"] = ipg["mcr_family"].replace("", "missing")

    # build protein -> representative info mapping (prefer rows with subfamily)
    prot_to_info = {}
    for _, r in ipg.iterrows():
        p = r["protein_n"]
        if not p:
            continue
        candidate = {
            "mcr_subfamily": None if (r.get("mcr_subfamily") or "").lower() == "missing" else (r.get("mcr_subfamily") or ""),
            "mcr_family": None if (r.get("mcr_family") or "").lower() == "missing" else (r.get("mcr_family") or ""),
        }
        cur = prot_to_info.get(p)
        if cur is None:
            prot_to_info[p] = candidate
        else:
            if not cur.get("mcr_subfamily") and candidate.get("mcr_subfamily"):
                prot_to_info[p] = candidate

    print(f"[INFO] Parsing MMSEQS file: {mmseq_path}")
    best_by_sub = load_mmseq_best_by_subject(mmseq_path)
    print(f"[INFO] MMSEQS subjects found: {len(best_by_sub)}")

    fasta_lengths = {}
    if fasta_paths:
        print(f"[INFO] Loading FASTA lengths from {len(fasta_paths)} file(s)")
        fasta_lengths = load_fasta_lengths(fasta_paths)
        print(f"[INFO] FASTA sequences loaded: {len(fasta_lengths)}")

    # Prepare output columns: only these extras appended
    ipg["closest_family"] = "missing"
    ipg["closest_subfamily"] = "missing"
    ipg["ref_pident"] = ""
    ipg["ref_qcov"] = ""

    missing_queries = []
    assigned_mmseq = 0
    mmseq_query_not_in_ipg = set()

    # iterate rows and use only query_accession (subject in mmseqs)
    for idx, row in ipg.iterrows():
        subj = row["query_n"]
        if not subj:
            missing_queries.append("")
            continue
        best = best_by_sub.get(subj)
        if not best:
            missing_queries.append(subj)
            continue
        mm_q, pident, alnlen, qlen = best
        info = prot_to_info.get(mm_q)
        if not info:
            mmseq_query_not_in_ipg.add(mm_q)
            missing_queries.append(subj)
            continue
        fam = info.get("mcr_family") or "missing"
        sub = info.get("mcr_subfamily") or "missing"
        ipg.at[idx, "closest_family"] = fam
        ipg.at[idx, "closest_subfamily"] = sub
        ipg.at[idx, "ref_pident"] = f"{pident:.3f}"
        # compute qcov using fasta_lengths for mm_q when available (denominator = length(mm_q))
        qcov = ""
        if alnlen is not None:
            seq_len = fasta_lengths.get(mm_q)
            if seq_len:
                try:
                    qcov_val = float(alnlen) / float(seq_len) * 100.0
                    qcov = f"{qcov_val:.3f}"
                except Exception:
                    qcov = ""
            else:
                # if qlen field present in mmseqs take it as fallback
                if qlen:
                    try:
                        qcov_val = float(alnlen) / float(qlen) * 100.0
                        qcov = f"{qcov_val:.3f}"
                    except Exception:
                        qcov = ""
        ipg.at[idx, "ref_qcov"] = qcov
        assigned_mmseq += 1

    # drop helper cols (do not save)
    for col in ("query_n", "protein_n", "mcr_subfamily", "mcr_family"):
        if col in ipg.columns:
            ipg = ipg.drop(columns=[col])

    out_csv.parent.mkdir(parents=True, exist_ok=True)
    ipg.to_csv(out_csv, index=False)
    print(f"[OK] Wrote updated IPG CSV -> {out_csv}")

    missing_unique = sorted({q for q in missing_queries if q})
    if missing_file:
        missing_file.parent.mkdir(parents=True, exist_ok=True)
        with missing_file.open("w") as fh:
            for q in missing_unique:
                fh.write(q + "\n")
        print(f"[OK] Wrote queries not found in MMSEQS -> {missing_file} (count: {len(missing_unique)})")

    counts = {
        "mmseqs_assigned": int(assigned_mmseq),
        "mmseq_query_not_in_ipg": int(len(mmseq_query_not_in_ipg)),
        "queries_missing_in_mmseqs": int(len(missing_unique)),
    }
    pd.DataFrame([counts]).T.reset_index().rename(columns={"index":"status",0:"count"}).to_csv(summary_csv, index=False)
    print(f"[OK] Wrote summary -> {summary_csv}")
    print("[DONE] assigned_mmseq:", assigned_mmseq, "mmseq_query_not_in_ipg:", len(mmseq_query_not_in_ipg))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ipg", required=True, type=Path, help="input IPG CSV")
    ap.add_argument("--mmseq", required=True, type=Path, help="MMSEQS m8 results")
    ap.add_argument("--fasta", required=False, type=Path, nargs="*", help="one or more FASTA files to compute sequence lengths")
    ap.add_argument("--out", required=True, type=Path, help="output CSV")
    ap.add_argument("--summary", required=True, type=Path, help="summary CSV")
    ap.add_argument("--missing", required=True, type=Path, help="queries missing in mmseqs list")
    args = ap.parse_args()
    main(args.ipg, args.mmseq, args.fasta or [], args.out, args.summary, args.missing)
