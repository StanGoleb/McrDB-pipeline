"""CDS for the mcr contigs that stage 06 never parsed.

Stage 06 parses data/nuccore/gb_coex, the co-occurrence archive. The per-contig
records under data/nuccore/gb are a separate tree and were never fed to a
parser, so 3,830 mcr contigs ended up with no rows in contig_cds - 11% of the
set, and the loss is not uniform: it takes 66% of the chromosomal contigs in
the 50 kb - 1 Mb range, which is exactly the size class where genomic islands
are detectable. The records were on disk the whole time; nothing is fetched
here.

No FASTA is written. Stage 06 emits one, but these records include multi-Mb
chromosomes and the volume has no room for their sequence; only the CDS table
is needed downstream.

Input   data/results/cds_gb/targets.tsv   (nuc_core, assembly) from the deployed DB
        data/nuccore/gb/<assembly|NO_ASM>/<accession>.<v>.gb
Output  data/results/cds_gb/cds_features.parquet / .csv
        data/results/cds_gb/parse_log.tsv

Run through pipeline/30_parse_gb_missing_cds.sh.
"""
import glob
import gzip
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pandas as pd
from Bio import SeqIO

ROOT = Path(os.environ["MGR_ROOT"])
GB_DIR = ROOT / "data/nuccore/gb"
OUT_DIR = ROOT / "data/results/cds_gb"
OUT_DIR.mkdir(parents=True, exist_ok=True)
TARGETS = Path(os.environ.get("CDSGB_TARGETS", OUT_DIR / "targets.tsv"))
THREADS = int(os.environ.get("SLURM_NTASKS") or os.environ.get("CDSGB_THREADS") or 8)


def gb_path(assembly, nuc_core):
    """Records for contigs with no assembly_id are filed under NO_ASM."""
    dirs = [assembly] if assembly else []
    dirs.append("NO_ASM")
    for d in dirs:
        for pat in (f"{nuc_core}.*.gb", f"{nuc_core}.gb",
                    f"{nuc_core}.*.gb.gz", f"{nuc_core}.gb.gz"):
            hits = glob.glob(str(GB_DIR / d / pat))
            if hits:
                return hits[0]
    return None


def parse_one(task):
    nuc_core, assembly = task
    src = gb_path(assembly, nuc_core)
    if src is None:
        return nuc_core, "no_genbank", []
    try:
        if src.endswith(".gz"):
            with gzip.open(src, "rt") as fh:
                rec = SeqIO.read(fh, "genbank")
        else:
            rec = SeqIO.read(src, "genbank")
    except Exception as e:
        return nuc_core, f"parse_failed:{type(e).__name__}", []

    rows = []
    for f in rec.features:
        if f.type != "CDS":
            continue
        try:
            start, end, strand = int(f.location.start), int(f.location.end), f.location.strand
        except Exception:
            continue
        rows.append({
            "nucleotide": rec.id,
            "start": start,
            "end": end,
            "strand": strand,
            "gene": f.qualifiers.get("gene", [""])[0],
            "product": f.qualifiers.get("product", [""])[0],
            "protein_id": f.qualifiers.get("protein_id", [""])[0],
        })
    return nuc_core, "ok", rows


def main():
    targets = []
    with open(TARGETS) as fh:
        first = fh.readline().rstrip("\n").split("\t")
        if first and first[0] and not first[0].lower().startswith("nuc"):
            targets.append((first[0], first[1] if len(first) > 1 else ""))
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p and p[0]:
                targets.append((p[0], p[1] if len(p) > 1 else ""))
    print(f"[cds_gb] {len(targets)} contigs to parse from {GB_DIR}", flush=True)

    all_rows, log_rows = [], []
    done = 0
    with ProcessPoolExecutor(max_workers=THREADS) as ex:
        for nuc, status, rows in ex.map(parse_one, targets, chunksize=16):
            log_rows.append((nuc, status, len(rows)))
            all_rows.extend(rows)
            done += 1
            if done % 250 == 0:
                print(f"[cds_gb] {done}/{len(targets)}  cds so far {len(all_rows):,}", flush=True)

    df = pd.DataFrame(all_rows)
    df.to_parquet(OUT_DIR / "cds_features.parquet", index=False)
    df.to_csv(OUT_DIR / "cds_features.csv", index=False)
    with open(OUT_DIR / "parse_log.tsv", "w") as fh:
        fh.write("nuc_core\tstatus\tn_cds\n")
        for r in log_rows:
            fh.write("\t".join(str(x) for x in r) + "\n")

    ok = sum(1 for _, s, _ in log_rows if s == "ok")
    withcds = sum(1 for _, s, n in log_rows if s == "ok" and n > 0)
    print(f"[cds_gb] parsed {ok}/{len(targets)} records, {withcds} with at least one CDS")
    print(f"[cds_gb] {len(all_rows):,} CDS rows -> {OUT_DIR}")
    for st in sorted({s for _, s, _ in log_rows}):
        if st != "ok":
            print(f"[cds_gb] {st}: {sum(1 for _, s, _ in log_rows if s == st)}")


if __name__ == "__main__":
    main()
