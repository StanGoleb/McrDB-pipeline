#!/usr/bin/env python3
"""How often mcr lies inside a genomic island, against how often it would by chance.

IslandPath-DIMOB (stage 18) calls islands on the chromosomal mcr contigs. The
observed figure is the share of mcr genes inside a called island. The expected
one is the share of the contig's sequence the islands cover: a gene dropped at
a random position lands in an island with exactly that probability. Their ratio
is the enrichment.

Two things decide whether the comparison means anything.

Contig length. DIMOB scores dinucleotide bias against the composition of the
sequence it is handed and is documented for complete genomes. On a short contig
it does not call false islands, it calls none, so short contigs add mcr genes to
the denominator that could not have been placed in an island either way. The
result is therefore reported per length stratum, together with the share of
contigs in each stratum that received any call, and the headline figure is
taken on contigs of at least --min-length.

Twins. The island inputs hold both the INSDC and the RefSeq copy of a contig,
which would count every such gene twice. Only contigs in the deduplicated set -
the nucleotide record each protein record kept - are used.

Family labels follow the protein table: the depositor's family where there is
one, "candidates" for records below every family threshold. Records placed in a
family by threshold are reported under "assigned" rather than mixed into the
family they were placed in. A label belongs to a gene, not to a contig: each
island row is matched by its coordinates to the mcr hit at that position and so
to its protein accession, because a chromosome can carry two mcr genes of
different families.

Writes two tables: one row per length stratum, and one row per family on the
contigs of at least --min-length.

Usage:
  python3 jobs/island_enrichment.py ISLAND_DIR proteins.sqlite genomes.sqlite thresholds.json OUT_DIR
          [--min-length 1000000]
"""
import argparse
import csv
import json
import os
import re
import sqlite3
import sys
from collections import defaultdict

STRATA = [(0, 50_000, "< 50 kb"), (50_000, 200_000, "50-200 kb"),
          (200_000, 1_000_000, "0.2-1 Mb"), (1_000_000, 3_000_000, "1-3 Mb"),
          (3_000_000, 10 ** 12, "> 3 Mb")]


def versionless(acc):
    return re.sub(r"\.\d+$", "", (acc or "").strip())


def merged_length(spans):
    total, cur = 0, None
    for s, e in sorted(spans):
        if cur and s <= cur[1]:
            cur[1] = max(cur[1], e)
        else:
            if cur:
                total += cur[1] - cur[0] + 1
            cur = [s, e]
    if cur:
        total += cur[1] - cur[0] + 1
    return total


def record_labels(db, thresholds):
    """Deduplicated contig -> labels of its records, and protein accession -> label.

    Every accession a record carries is mapped, folded ones included, since the
    hit at a given position may name either copy of a twin pair.
    """
    con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    contigs, by_acc = {}, {}
    for sfam, cfam, pid, nuc, acc, folded in con.execute(
            "SELECT src_mcr_family, mcrdb_closest_family, mcrdb_closest_pident, "
            "src_nucleotide_accession, src_protein_accession, "
            "mcrdb_source_protein_accessions FROM proteins"):
        if sfam != "missing":
            lab = sfam
        else:
            t = thresholds.get(cfam)
            lab = "assigned" if (pid is not None and t is not None and pid >= t) else "candidates"
        contigs.setdefault(versionless(nuc), []).append(lab)
        for a in {acc, *json.loads(folded or "[]")}:
            if a:
                by_acc.setdefault(a, set()).add(lab)
    return contigs, by_acc


def gene_accessions(genomes_db):
    """(contig without version, start, end) -> protein accession of the mcr hit."""
    con = sqlite3.connect(f"file:{genomes_db}?mode=ro", uri=True)
    return {(versionless(c), s, e): a for c, s, e, a in con.execute(
        "SELECT contig_id, hit_start, hit_end, protein_accession FROM hits WHERE is_mcr=1")}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("island_dir")
    ap.add_argument("db")
    ap.add_argument("genomes")
    ap.add_argument("thresholds")
    ap.add_argument("out_dir")
    ap.add_argument("--min-length", type=int, default=1_000_000)
    a = ap.parse_args()

    dedup, by_acc = record_labels(a.db, json.load(open(a.thresholds)))
    acc_at = gene_accessions(a.genomes)

    spans = defaultdict(list)
    for r in csv.DictReader(open(os.path.join(a.island_dir, "islands.tsv")), delimiter="\t"):
        spans[r["nuc_core"]].append((int(r["island_start"]), int(r["island_end"])))

    length = {}
    for r in csv.DictReader(open(os.path.join(a.island_dir, "island_targets.tsv")), delimiter="\t"):
        if r["nuc_core"] in dedup:
            length[r["nuc_core"]] = int(r["length"])

    genes = defaultdict(list)                     # contig -> [(label, in_island) per mcr gene]
    unmatched = 0
    for r in csv.DictReader(open(os.path.join(a.island_dir, "mcr_in_islands.tsv")), delimiter="\t"):
        if r["nuc_core"] not in length:
            continue
        acc = acc_at.get((r["nuc_core"], int(r["mcr_start"]), int(r["mcr_end"])))
        labs = by_acc.get(acc, set())
        if not labs and len(dedup[r["nuc_core"]]) == 1:
            # No mcr hit at these coordinates (taken from the GenBank record);
            # a contig with a single record can only hold that record's gene.
            labs = set(dedup[r["nuc_core"]])
        if not labs:
            unmatched += 1
        lab = next(iter(labs)) if len(labs) == 1 else ("unmatched" if not labs else "ambiguous")
        genes[r["nuc_core"]].append((lab, r["in_island"] == "1"))

    n_all = sum(1 for _ in csv.DictReader(open(os.path.join(a.island_dir, "island_targets.tsv")), delimiter="\t"))
    print(f"[INFO] {len(length):,} deduplicated contigs of {n_all:,} target rows "
          f"(twins and records outside the protein table left out)")

    os.makedirs(a.out_dir, exist_ok=True)
    strata_out = os.path.join(a.out_dir, "island_strata.tsv")
    with open(strata_out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["stratum", "contigs", "contigs_with_call_pct", "mcr_genes",
                    "observed_pct", "expected_pct", "enrichment"])
        print(f"\n{'stratum':<11}{'contigs':>8}{'called':>8}{'genes':>7}{'observed':>10}{'expected':>10}{'ratio':>7}")
        for lo, hi, name in STRATA:
            cs = [c for c, L in length.items() if lo <= L < hi]
            cov = sum(merged_length(spans.get(c, [])) for c in cs)
            tot = sum(length[c] for c in cs)
            flags = [f for c in cs for _, f in genes.get(c, [])]
            called = sum(1 for c in cs if spans.get(c))
            obs = sum(flags) / len(flags) * 100 if flags else 0.0
            exp = cov / tot * 100 if tot else 0.0
            ratio = obs / exp if exp else float("nan")
            w.writerow([name, len(cs), round(called / len(cs) * 100, 1) if cs else 0,
                        len(flags), round(obs, 2), round(exp, 2), round(ratio, 2)])
            print(f"{name:<11}{len(cs):>8,}{(called / len(cs) * 100 if cs else 0):>7.0f}%{len(flags):>7,}"
                  f"{obs:>9.1f}%{exp:>9.2f}%{ratio:>6.1f}x")

    big = [c for c, L in length.items() if L >= a.min_length]
    cov = sum(merged_length(spans.get(c, [])) for c in big)
    tot = sum(length[c] for c in big)
    expected = cov / tot * 100
    per = defaultdict(lambda: [0, 0])
    for c in big:
        for lab, f in genes.get(c, []):
            per[lab][1] += 1
            per[lab][0] += f
    n_in = sum(v[0] for v in per.values())
    n_tot = sum(v[1] for v in per.values())

    fam_out = os.path.join(a.out_dir, "island_families.tsv")
    with open(fam_out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["label", "mcr_in_island", "mcr_genes", "observed_pct", "expected_pct"])
        w.writerow(["all", n_in, n_tot, round(n_in / n_tot * 100, 2), round(expected, 2)])
        for lab, (i, t) in sorted(per.items(), key=lambda kv: -kv[1][1]):
            w.writerow([lab, i, t, round(i / t * 100, 2), round(expected, 2)])

    print(f"\n[DONE] contigs >= {a.min_length / 1e6:g} Mb: {n_in}/{n_tot} mcr genes in an island "
          f"= {n_in / n_tot * 100:.1f}% against {expected:.2f}% expected "
          f"({n_in / n_tot * 100 / expected:.1f}x)")
    for lab, (i, t) in sorted(per.items(), key=lambda kv: -kv[1][1]):
        print(f"  {lab:<11}{i:>5}/{t:<5} {i / t * 100:5.1f}%")
    print(f"[DONE] {strata_out}\n[DONE] {fam_out}")


if __name__ == "__main__":
    sys.exit(main())
