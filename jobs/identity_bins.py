"""Binned identity counts for the per-family identity panels.

Recreates the analysis behind the original notebook figure on the current
all-vs-116 search: for every record, how similar it is to each of the 116
subfamily prototypes, binned by identity and split by which family the prototype
belongs to.

Both the query's family and the target's come from the depositor annotation
carried on the protein accession, not from the classification this same search
produces, so the panels are not circular. The m8 query and target fields are
accession|nucleotide|coords, so the accession is the part before the first bar.

Input : data/results/AllVs116/mmseqsAllVs116_2.m8
        an accession -> family/subfamily table (ACC_FAMILY, default /tmp/acc_family.tsv)
Output: data/results/AllVs116/identity_bins.tsv
"""
import os
from collections import Counter
from pathlib import Path

ROOT = Path(os.environ["MGR_ROOT"])
M8 = ROOT / "data/results/AllVs116/mmseqsAllVs116_2.m8"
MAP = Path(os.environ.get("ACC_FAMILY", "/tmp/acc_family.tsv"))
OUT = ROOT / "data/results/AllVs116/identity_bins.tsv"


def acc(field):
    return field.split("|", 1)[0].strip()


def main():
    fam, sub = {}, {}
    with open(MAP) as fh:
        next(fh)
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 3 or not p[0]:
                continue
            if p[1] and p[1].lower() != "missing":
                fam[p[0]] = p[1]
            if p[2] and p[2].lower() != "missing":
                sub[p[0]] = p[2]
    print(f"[bins] {len(fam):,} accessions with a family label", flush=True)

    counts = Counter()
    seen = no_q = no_t = 0
    with open(M8) as fh:
        for line in fh:
            f = line.split("\t", 3)
            if len(f) < 3:
                continue
            seen += 1
            qf = fam.get(acc(f[0]))
            if qf is None:
                no_q += 1
                continue
            tf = fam.get(acc(f[1]))
            if tf is None:
                no_t += 1
                tf = "other"
            try:
                pid = float(f[2])
            except ValueError:
                continue
            counts[(qf, sub.get(acc(f[0]), ""), tf, int(pid))] += 1
            if seen % 2_000_000 == 0:
                print(f"[bins] {seen:,} rows", flush=True)

    with open(OUT, "w") as out:
        out.write("query_family\tquery_subfamily\ttarget_family\tbin_low\tn\n")
        for (qf, qs, tf, b), n in sorted(counts.items()):
            out.write(f"{qf}\t{qs}\t{tf}\t{b}\t{n}\n")
    print(f"[bins] read {seen:,} rows; {no_q:,} without a query family, {no_t:,} without a target family")
    print(f"[bins] wrote {len(counts):,} bins -> {OUT}")


if __name__ == "__main__":
    main()
