#!/usr/bin/env python3
"""Confirm that each stage left behind what it is supposed to produce.

Three stages had a completeness check and the other forty-eight had none, so a
stage that half-finished reported success and the gap only surfaced twenty
stages later as an unexplained absence in the final database. Every stage now
runs under `set -e`, which stops a command that fails outright; this catches the
other case, where the command exits zero having written nothing or written a
truncated file.

It is deliberately shallow. It asks whether the output exists and is larger than
a floor that no real run falls below, not whether its contents are right, which
is what the per-stage checks and the figures are for. A shallow check that runs
after every stage is worth more than a deep one nobody runs.

    python3 checks/check_stage_outputs.py            # every stage
    python3 checks/check_stage_outputs.py 23 23b     # named stages only

Exits non-zero when anything expected is missing or suspiciously small.
"""
import os
import sys
from glob import glob
from pathlib import Path

ROOT = Path(os.environ.get("MGR_ROOT", "."))
DATA = ROOT / "data"
RESULTS = DATA / "results"

KB, MB = 1024, 1024 * 1024

# Two kinds of expectation.
#
# FILES is a glob and a floor on the total size, for outputs that are a handful
# of files. TREES is a directory and a floor on how many entries it holds, for
# the archives: data/nuccore/gb_coex alone is hundreds of thousands of files and
# walking it would make the check slower than the stage it follows.

# stage -> list of (glob relative to data/, minimum total bytes, what it is)
EXPECTED = {
    "01": [("mmseqs/raw/*", 1 * MB, "search results against nr")],
    "04": [("ipg/dedup/*", 100 * KB, "deduplicated IPG table")],
    "09": [
        ("results/genomad/*_aggregated_classification/*.tsv", 1 * MB, "geNomad per-contig scores"),
        ("results/genomad/*_summary/*_virus_summary.tsv", 10 * KB, "geNomad virus summary"),
        ("results/genomad/*_find_proviruses/*provirus.tsv", 10 * KB, "provirus coordinates"),
        ("results/mobsuite/*", 100 * KB, "MOB-suite typing"),
    ],
    "11": [
        ("results/amrfinder/*", 100 * KB, "AMRFinderPlus tables"),
        ("results/metgenedb/*", 100 * KB, "MetGeneDB hits"),
        ("results/methmm/*", 100 * KB, "MetHMM hits"),
        ("results/eggnog/*", 1 * MB, "eggNOG annotation"),
    ],
    "13": [("results/AllVs116/*.m8", 1 * MB, "alignments against the reference prototypes")],
    "23": [
        ("results/neighborhoods/flankseq/flank_proteins.faa", 10 * MB, "flanking proteins"),
        # A locus is around nine flanking genes, so this file holds a few hundred
        # thousand sequences. Far more than that means the window did not apply
        # and whole replicons were taken instead.
        ("results/neighborhoods/flankseq/flank_meta.tsv", 1 * MB, "flanking gene coordinates"),
        ("results/neighborhoods/flankseq/clust_cluster.tsv", 1 * MB, "orthologue clustering"),
    ],
    "23b": [
        ("results/neighborhoods/neighborhood_group_map.tsv", 100 * KB, "contig to group"),
        ("results/neighborhoods/neighborhood_variant_map.tsv", 100 * KB, "contig to variant"),
        ("results/neighborhoods/neighborhood_group_reps.tsv", 10 * KB, "group representatives"),
    ],
    "24": [("results/clinker_groups/*.html", 10 * MB, "clinker figures")],
    "22": [("results/vcontact/out/genome_by_genome_overview.csv", 100 * KB, "vConTACT2 assignment")],
    "31": [("results/cds_full/cds_full.sqlite", 100 * MB, "windowed CDS table")],
    "33": [("results/eggnog/eggnog_mcr.sqlite", 100 * MB, "parsed eggNOG")],
    "34": [("results/neighborhoods/sweep/sweep.tsv", 500, "threshold sweep")],
}


# stage -> list of (directory relative to data/, minimum entries, what it is)
TREES = {
    "03": [("ipg", 1, "Identical Protein Group tables")],
    "05": [("nuccore/gb_coex", 100, "fetched GenBank records")],
    "09": [("results/tncomp", 1, "TnComp elements")],
    "27": [("results/islands", 1, "genomic islands")],
    "36": [("results/bigscape", 1, "BiG-SCAPE grouping")],
}


def check_trees(entries):
    ok = True
    for rel, floor, what in entries:
        d = DATA / rel
        if not d.is_dir():
            print(f"  MISSING  {what}: no directory at data/{rel}")
            ok = False
            continue
        # Counting the top level only: these trees are far too large to walk.
        n = sum(1 for _ in os.scandir(d))
        if n < floor:
            print(f"  SHORT    {what}: data/{rel} holds {n} entries, expected at least {floor}")
            ok = False
        else:
            print(f"  ok       {what}: data/{rel}, {n} entries")
    return ok


def check(stage, patterns):
    ok = True
    for pattern, floor, what in patterns:
        matches = glob(str(DATA / pattern), recursive=True)
        files = [m for m in matches if os.path.isfile(m)]
        size = sum(os.path.getsize(f) for f in files)
        if not files:
            print(f"  MISSING  {what}: nothing matches data/{pattern}")
            ok = False
        elif size < floor:
            print(f"  SHORT    {what}: {len(files)} file(s), {size / MB:.1f} MB, expected at least {floor / MB:.1f} MB")
            ok = False
        else:
            print(f"  ok       {what}: {len(files)} file(s), {size / MB:.1f} MB")
    return ok


def main(stages):
    if not (DATA.exists()):
        sys.exit(f"data directory not found at {DATA}; set MGR_ROOT")
    known = set(EXPECTED) | set(TREES)
    wanted = stages or sorted(known, key=lambda s: (int("".join(c for c in s if c.isdigit())), s))
    failed = []
    for stage in wanted:
        if stage not in EXPECTED and stage not in TREES:
            print(f"stage {stage}: nothing recorded to check")
            continue
        print(f"stage {stage}:")
        ok = check(stage, EXPECTED.get(stage, []))
        if stage in TREES and not check_trees(TREES[stage]):
            ok = False
        if not ok:
            failed.append(stage)
    if failed:
        sys.exit(f"\nincomplete: {', '.join(failed)}")
    print("\nall checked stages left their expected output")


if __name__ == "__main__":
    main(sys.argv[1:])
