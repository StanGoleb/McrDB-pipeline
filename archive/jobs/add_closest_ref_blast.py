#!/usr/bin/env python3
"""
Assign closest_family/closest_subfamily using BLAST results.

For each row in IPG CSV:
 - take query_accession (normalized prefix before '|')
 - look up the best BLAST hit for that query (best pident, tiebreak bitscore)
 - map the BLAST subject accession (normalized) to IPG protein entries to obtain family/subfamily
 - compute ref_pident and ref_qcov (aln_len / subject_seq_len * 100) if FASTA with subject lengths provided

Outputs:
 - updated IPG CSV with added columns: closest_family, closest_subfamily, ref_pident, ref_qcov
 - summary CSV (--summary)
 - list of queries not found in BLAST (--missing)

Usage:
python3 jobs/add_closest_ref_blast.py \
  --ipg data/ipg/meta/ipg_dedup_v5_w_meta.csv \
  --blast data/results/AllVs116/all_vs_all_blast_filtered.txt \
  --fasta data/results/AllVs116/ref116_proteins.fasta \
  --out data/ipg/meta/ipg_dedup_v5_meta2blast.csv \
  --summary data/ipg/meta/closest_ref_summary_blast.csv \
  --missing data/ipg/meta/queries_missing_in_blast.txt
"""
from pathlib import Path
import argparse
import re
import pandas as pd

SUBFAM_RE = re.compile(r"(mcr-\d+\.\d+)", re.IGNORECASE)
FAM_RE = re.compile(r"(mcr-\d+)", re.IGNORECASE)


def norm_pref(s: str) -> str:
    if pd.isna(s) or s is None:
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


def load_fasta_lengths(fasta_paths):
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


def load_blast_best_by_query(blast_path: Path):
    """
    Parse BLAST (m8/outfmt6) and choose best subject per query.
    Expects at least 12 columns (standard outfmt6): qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore
    Additional columns allowed.
    Returns dict: q_norm -> (best_s_norm, best_pident, best_alnlen, best_bitscore, optional_qlen)
    """
    best = {}
    with blast_path.open() as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            cols = line.split("\t")
            if len(cols) < 12:
                # skip malformed
                continue
            q_raw = cols[0]; s_raw = cols[1]
            try:
                pident = float(cols[2])
            except:
                continue
            try:
                alnlen = int(float(cols[3]))
            except:
                alnlen = None
            try:
                bits = float(cols[11])
            except:
                bits = 0.0
            q = norm_pref(q_raw)
            s = norm_pref(s_raw)
            # optional: detect qlen if present (common when outfmt extended)
            qlen = None
            # if file contains extra columns and one of them is qlen we can't reliably detect it;
            # if the user included qlen at a known position modify this function accordingly.
            cur = best.get(q)
            if cur is None:
                best[q] = (s, pident, alnlen, bits, qlen)
            else:
                # prefer higher pident; if equal, prefer higher bitscore
                _, cur_pident, _, cur_bits, _ = cur
                if pident > cur_pident or (pident == cur_pident and bits > cur_bits):
                    best[q] = (s, pident, alnlen, bits, qlen)
    return best


def main(ipg_csv: Path, blast_path: Path, fasta_paths: list[Path], out_csv: Path, summary_csv: Path, missing_file: Path):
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

    print(f"[INFO] Parsing BLAST file: {blast_path}")
    best_by_q = load_blast_best_by_query(blast_path)
    print(f"[INFO] BLAST queries with best hits: {len(best_by_q)}")

    fasta_lengths = {}
    if fasta_paths:
        print(f"[INFO] Loading FASTA lengths from {len(fasta_paths)} file(s)")
        fasta_lengths = load_fasta_lengths(fasta_paths)
        print(f"[INFO] FASTA sequences loaded: {len(fasta_lengths)}")

    # Prepare output columns
    ipg["closest_family"] = "missing"
    ipg["closest_subfamily"] = "missing"
    ipg["ref_pident"] = ""
    ipg["ref_qcov"] = ""

    missing_queries = []
    assigned = 0
    subject_not_in_ipg = set()

    for idx, row in ipg.iterrows():
        q = row["query_n"]
        if not q:
            missing_queries.append("")
            continue
        best = best_by_q.get(q)
        if not best:
            missing_queries.append(q)
            continue
        s_norm, pident, alnlen, bitscore, qlen = best
        # find family/subfamily for subject s_norm in prot_to_info
        info = prot_to_info.get(s_norm)
        if not info:
            subject_not_in_ipg.add(s_norm)
            missing_queries.append(q)
            continue
        fam = info.get("mcr_family") or "missing"
        sub = info.get("mcr_subfamily") or "missing"
        ipg.at[idx, "closest_family"] = fam
        ipg.at[idx, "closest_subfamily"] = sub
        ipg.at[idx, "ref_pident"] = f"{pident:.3f}"
        # compute qcov relative to subject seq length if available
        qcov = ""
        if alnlen is not None:
            subj_len = fasta_lengths.get(s_norm)
            if subj_len:
                try:
                    qcov_val = float(alnlen) / float(subj_len) * 100.0
                    qcov = f"{qcov_val:.3f}"
                except Exception:
                    qcov = ""
            else:
                # fallback: if qlen present in BLAST line (not implemented auto-detect), skip
                qcov = ""
        ipg.at[idx, "ref_qcov"] = qcov
        assigned += 1

    # drop helpers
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
        print(f"[OK] Wrote queries not found in BLAST -> {missing_file} (count: {len(missing_unique)})")

    counts = {
        "blast_assigned": int(assigned),
        "subject_not_in_ipg": int(len(subject_not_in_ipg)),
        "queries_missing_in_blast": int(len(missing_unique)),
    }
    pd.DataFrame([counts]).T.reset_index().rename(columns={"index": "status", 0: "count"}).to_csv(summary_csv, index=False)
    print(f"[OK] Wrote summary -> {summary_csv}")
    print("[DONE] assigned:", assigned, "subject_not_in_ipg:", len(subject_not_in_ipg))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ipg", required=True, type=Path, help="input IPG CSV")
    ap.add_argument("--blast", required=True, type=Path, help="BLAST tabular (outfmt6) file")
    ap.add_argument("--fasta", required=False, type=Path, nargs="*", help="FASTA files to read subject seq lengths (prefer ref FASTA)")
    ap.add_argument("--out", required=True, type=Path, help="output CSV (ipg_dedup_v5_meta2blast.csv)")
    ap.add_argument("--summary", required=True, type=Path, help="summary CSV")
    ap.add_argument("--missing", required=True, type=Path, help="queries missing in BLAST list")
    args = ap.parse_args()
    main(args.ipg, args.blast, args.fasta or [], args.out, args.summary, args.missing)
