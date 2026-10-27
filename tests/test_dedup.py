"""Tests for jobs/dedup.py.

Coordinates in the twin cases are taken from real records of the dataset, so a
change to the rules that would let those duplicates back in fails here.

    pytest tests/
"""
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "jobs"))
from dedup import dedup, stop_end  # noqa: E402

COLUMNS = ["protein", "nucleotide", "assembly", "start", "stop", "strand"]


def run(rows):
    kept, counts, _, _ = dedup(pd.DataFrame(rows, columns=COLUMNS))
    return kept, counts


def proteins(kept):
    return set(kept["protein"])


def test_stop_end_follows_the_strand():
    assert stop_end(100, 200, "+") == 200
    assert stop_end(100, 200, "-") == 100


def test_twins_with_identical_coordinates_keep_refseq():
    kept, counts = run([
        ("AAA00001.1", "CP000001.1", "GCA_000000001.1", 1000, 2626, "+"),
        ("WP_000000001.1", "NZ_CP000001.1", "GCF_000000001.1", 1000, 2626, "+"),
    ])
    assert proteins(kept) == {"WP_000000001.1"}
    assert counts["twin records of one sequence"] == 1


def test_twins_differing_in_start_codon_plus_strand():
    # MF344583: RefSeq moved the start 36 bp downstream, the stop is shared
    kept, _ = run([
        ("AVE24673.1", "MF344583.1", None, 147478, 149134, "+"),
        ("WP_001572373.1", "NZ_MF344583.1", None, 147514, 149134, "+"),
    ])
    assert proteins(kept) == {"WP_001572373.1"}


def test_twins_differing_in_start_codon_minus_strand():
    # AYDO01000050: on the minus strand the stop codon is the lower coordinate
    kept, _ = run([
        ("ESB98513.1", "AYDO01000050.1", "GCA_000474325.1", 8592, 10248, "-"),
        ("WP_001572373.1", "NZ_AYDO01000050.1", "GCF_000474325.1", 8592, 10212, "-"),
    ])
    assert proteins(kept) == {"WP_001572373.1"}


def test_folded_twin_is_kept_as_cross_reference():
    kept, _ = run([
        ("ESB98513.1", "AYDO01000050.1", "GCA_000474325.1", 8592, 10248, "-"),
        ("WP_001572373.1", "NZ_AYDO01000050.1", "GCF_000474325.1", 8592, 10212, "-"),
    ])
    row = kept.iloc[0]
    assert json.loads(row["source_protein_accessions"]) == ["ESB98513.1", "WP_001572373.1"]
    assert json.loads(row["source_dbs"]) == ["INSDC", "RefSeq"]


def test_second_locus_only_on_the_insdc_copy_is_kept():
    # OP242230: the INSDC record carries two mcr genes, RefSeq annotates one.
    # The shared locus collapses to RefSeq; the other is a distinct gene.
    kept, _ = run([
        ("WBW53828.1", "OP242230.1", None, 18081, 19757, "-"),
        ("WBW53837.1", "OP242230.1", None, 26930, 28606, "-"),
        ("WP_065804663.1", "NZ_OP242230.1", None, 26930, 28555, "-"),
    ])
    assert proteins(kept) == {"WBW53828.1", "WP_065804663.1"}


def test_same_coordinates_on_the_other_strand_are_different_loci():
    kept, _ = run([
        ("AAA00001.1", "CP000001.1", None, 1000, 2626, "+"),
        ("AAA00002.1", "CP000001.1", None, 1000, 2626, "-"),
    ])
    assert len(kept) == 2


def test_clones_in_different_isolates_are_kept():
    # the same gene at the same coordinates on two unrelated sequences
    kept, _ = run([
        ("AAA00001.1", "CP000001.1", "GCA_000000001.1", 1000, 2626, "+"),
        ("AAA00002.1", "CP000002.1", "GCA_000000002.1", 1000, 2626, "+"),
    ])
    assert len(kept) == 2


def test_clones_without_an_assembly_are_kept():
    # MW557326 and KU761327: two plasmids from different isolates, no assembly
    # on either, mcr-1 at the same coordinates. A missing assembly is not a
    # shared one.
    kept, counts = run([
        ("UDP42685.1", "MW557326.1", None, 3137, 4744, "-"),
        ("QBF56214.1", "KU761327.1", None, 3137, 4744, "-"),
    ])
    assert len(kept) == 2
    assert counts["repeat across the contigs of one assembly"] == 0


def test_refseqgene_copy_is_dropped_when_the_protein_is_on_a_genome():
    kept, counts = run([
        ("WP_000000001.1", "NZ_CP000001.1", "GCF_000000001.1", 1000, 2626, "+"),
        ("WP_000000001.1", "NG_000001.1", None, 1, 1626, "+"),
    ])
    assert proteins(kept) == {"WP_000000001.1"}
    assert set(kept["nucleotide"]) == {"NZ_CP000001.1"}
    assert counts["RefSeqGene copy of a gene already on a genome"] == 1
