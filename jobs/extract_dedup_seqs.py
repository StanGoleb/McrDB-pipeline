#!/usr/bin/env python3
import os
"""
Extract deduplicated protein sequences.

- Reads protein accession list from data/ipg/dedup/ipg_dedup_v5.parquet (column 'protein')
- Produces:
    data/results/116VsAll/filtered_proteins.ids          (one accession per line)
    data/results/116VsAll/filtered_proteins.fasta        (FASTA with ALL matched records from local file; keeps original headers)
    data/results/116VsAll/unique_proteins.fasta          (FASTA with ONE record per accession; header is canonical accession only)
    data/results/116VsAll/missing_filtered_proteins.ids  (accessions not found in local FASTA)

- Matching strategy: match by first token of FASTA header (fast and aligns with common headers).
- Hardcoded paths (matches project layout).

Usage:
    python3 jobs/extract_dedup_seqs.py
"""
import sys
from pathlib import Path
import time

ROOT = Path(os.environ["MCRDB_ROOT"])
PARQ = ROOT / "data" / "ipg" / "dedup" / "ipg_dedup_v5.parquet"
PROTEIN_FA = ROOT / "data" / "assemblies" / "parsed" / "nuccore_proteins.faa"

OUT_DIR = ROOT / "data" / "results" / "116VsAll"
OUT_IDS = OUT_DIR / "filtered_proteins.ids"
OUT_FASTA = OUT_DIR / "filtered_proteins.fasta"
OUT_UNIQUE_FASTA = OUT_DIR / "unique_proteins.fasta"
OUT_MISSING = OUT_DIR / "missing_filtered_proteins.ids"


def ts() -> str:
    return time.strftime("%Y-%m-%d %H:%M:%S")


def read_unique_proteins(parquet_path: Path) -> list[str]:
    print(f"[{ts()}] Reading protein accessions from {parquet_path}")
    prots = []
    try:
        import pyarrow.parquet as pq

        tbl = pq.read_table(parquet_path, columns=["protein"])
        prots = [
            None if v is None else str(v).strip()
            for v in tbl.column("protein").to_pylist()
        ]
    except Exception:
        try:
            import pandas as pd

            df = pd.read_parquet(parquet_path, columns=["protein"])
            prots = (
                df["protein"].astype(object).where(df["protein"].notna(), None).tolist()
            )
        except Exception as e:
            print("ERROR: cannot read parquet file with pyarrow or pandas:", e, file=sys.stderr)
            sys.exit(1)

    clean = [p for p in prots if p and str(p).strip() != ""]
    unique = sorted(set(clean))
    print(
        f"[{ts()}] Found {len(prots)} protein entries, {len(clean)} non-empty, {len(unique)} unique accessions"
    )
    return unique


def fasta_iter(path: Path):
    """Yield (header, sequence) tuples from FASTA file (streaming)."""
    with open(path, "r") as fh:
        header = None
        seq_lines = []
        for line in fh:
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq_lines)
                header = line[1:].rstrip("\n")
                seq_lines = []
            else:
                seq_lines.append(line.rstrip("\n"))
        if header is not None:
            yield header, "".join(seq_lines)


def write_ids_file(ids: list[str], out_path: Path):
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as fh:
        for a in ids:
            fh.write(a + "\n")
    print(f"[{ts()}] Wrote {len(ids)} ids to {out_path}")


def _build_index_first(ids_set: set[str]) -> dict[str, set[str]]:
    index_first: dict[str, set[str]] = {}
    for a in ids_set:
        if not a:
            continue
        tok = a.split()[0]
        key = tok[0] if tok else ""
        index_first.setdefault(key, set()).add(a)
    return index_first


def _header_matches_any_id(hdr: str, first_token: str, ids_set: set[str], index_first) -> bool:
    # direct first-token match (fast)
    if first_token in ids_set:
        return True

    # restricted candidate search by first character to speed up
    cands = index_first.get(first_token[0] if first_token else "", None)
    if cands:
        for cand in cands:
            if cand in hdr:
                return True
    return False


def _wrap_seq(seq: str, width: int = 60):
    for i in range(0, len(seq), width):
        yield seq[i : i + width]


def filter_fasta_by_ids(fasta_in: Path, ids_set: set[str], fasta_out: Path) -> set[str]:
    """
    Write ALL matching FASTA records (keeps original FASTA headers).
    Returns set of ids that were not found in any header.
    """
    print(f"[{ts()}] Scanning FASTA {fasta_in} and writing matches to {fasta_out}")
    found = 0
    fasta_out.parent.mkdir(parents=True, exist_ok=True)
    ids_remaining = set(ids_set)
    index_first = _build_index_first(ids_set)

    with open(fasta_out, "w") as out:
        for hdr, seq in fasta_iter(fasta_in):
            if not hdr:
                continue
            first_token = hdr.split()[0]
            if _header_matches_any_id(hdr, first_token, ids_set, index_first):
                out.write(f">{hdr}\n")
                for chunk in _wrap_seq(seq, 60):
                    out.write(chunk + "\n")
                found += 1
                # remove any ids that appear in this header (could be multiple)
                for a in list(ids_remaining):
                    if a in hdr:
                        ids_remaining.discard(a)

    print(f"[{ts()}] Wrote {found} sequences to {fasta_out}")
    return ids_remaining


def filter_fasta_unique_by_ids(fasta_in: Path, ids_set: set[str], fasta_out: Path) -> set[str]:
    """
    Write ONE FASTA record per accession in ids_set (first match wins).

    IMPORTANT:
      - Header in output is the canonical accession only (e.g. >ARP61909.1),
        not the full original header from the source FASTA.
    Returns set of ids that were not found.
    """
    print(f"[{ts()}] Scanning FASTA {fasta_in} and writing UNIQUE matches to {fasta_out}")
    written = 0
    fasta_out.parent.mkdir(parents=True, exist_ok=True)

    ids_remaining = set(ids_set)
    index_first = _build_index_first(ids_set)

    with open(fasta_out, "w") as out:
        for hdr, seq in fasta_iter(fasta_in):
            if not ids_remaining:
                break
            if not hdr:
                continue

            first_token = hdr.split()[0]

            # determine which id this header corresponds to (prefer exact first_token)
            matched_id = None
            if first_token in ids_remaining:
                matched_id = first_token
            else:
                # slower: look for any remaining id substring in hdr (restricted by 1st char)
                cands = index_first.get(first_token[0] if first_token else "", None)
                if cands:
                    for cand in cands:
                        if cand in ids_remaining and cand in hdr:
                            matched_id = cand
                            break

            if matched_id is None:
                continue

            # Write canonical header only (no |contig|coords etc.)
            out.write(f">{matched_id}\n")
            for chunk in _wrap_seq(seq, 60):
                out.write(chunk + "\n")

            written += 1
            ids_remaining.discard(matched_id)

    print(f"[{ts()}] Wrote {written} unique sequences to {fasta_out}")
    return ids_remaining


def main():
    if not PARQ.exists():
        print(f"ERROR: parquet file not found: {PARQ}", file=sys.stderr)
        sys.exit(2)
    if not PROTEIN_FA.exists():
        print(f"ERROR: protein FASTA not found: {PROTEIN_FA}", file=sys.stderr)
        sys.exit(3)

    unique_prots = read_unique_proteins(PARQ)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    write_ids_file(unique_prots, OUT_IDS)

    # Write "all matches" FASTA (legacy output)
    missing_all = filter_fasta_by_ids(PROTEIN_FA, set(unique_prots), OUT_FASTA)

    # Write "unique per accession" FASTA (new output; canonical headers)
    missing_unique = filter_fasta_unique_by_ids(PROTEIN_FA, set(unique_prots), OUT_UNIQUE_FASTA)

    # Missing should be the same set logically; if not, it's a useful warning
    if missing_all != missing_unique:
        print(
            f"[{ts()}] WARN: missing sets differ between filtered and unique outputs "
            f"(all={len(missing_all)}, unique={len(missing_unique)})"
        )

    # write missing ids (based on ALL matches)
    with open(OUT_MISSING, "w") as fh:
        for a in sorted(missing_all):
            fh.write(a + "\n")

    print(f"[{ts()}] Missing ids written: {OUT_MISSING} ({len(missing_all)})")
    print(f"[{ts()}] Done.")


if __name__ == "__main__":
    main()
