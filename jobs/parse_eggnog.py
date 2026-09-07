"""Bring the eggNOG functional annotation into the database.

Stage 11 runs emapper and writes 3.2 GB of per-protein annotation. This carries
it across as it is: one row per protein, the annotation fields kept whole, plus
a spelled-out COG category so the single letters mean something on the page.

emapper's query field is protein_accession|nucleotide_accession|start_end, so
both join keys are recoverable from it without a second lookup.

Input : data/results/eggnog/nuccore_proteins.emapper.annotations
Output: data/results/eggnog/eggnog_function.tsv
"""
import gzip
import os
from pathlib import Path

ROOT = Path(os.environ["MCRDB_ROOT"])
SRC = ROOT / "data/results/eggnog/nuccore_proteins.emapper.annotations"
OUT = ROOT / "data/results/eggnog/eggnog_function.tsv"

# emapper v2 column order, zero-based
Q, SEED, EVALUE, SCORE, OGS, LEVEL, COG, DESC, NAME, GOS, EC, KO = range(12)
PFAM = 20

# The single-letter COG functional categories. A protein can carry more than one.
# Note which letters this eggNOG version actually emits: X (mobilome), Y and R do
# not appear in it at all. Transposases are filed under L, not X - 73,523 of them
# - so looking for the mobilome category here finds nothing and means nothing.
COG_NAMES = {
    "J": "translation, ribosomal structure and biogenesis",
    "A": "RNA processing and modification",
    "K": "transcription",
    "L": "replication, recombination and repair",
    "B": "chromatin structure and dynamics",
    "D": "cell cycle control, cell division, chromosome partitioning",
    "Y": "nuclear structure",
    "V": "defence mechanisms",
    "T": "signal transduction mechanisms",
    "M": "cell wall, membrane and envelope biogenesis",
    "N": "cell motility",
    "Z": "cytoskeleton",
    "W": "extracellular structures",
    "U": "intracellular trafficking, secretion and vesicular transport",
    "O": "post-translational modification, protein turnover, chaperones",
    "X": "mobilome: prophages, transposons",
    "C": "energy production and conversion",
    "G": "carbohydrate transport and metabolism",
    "E": "amino acid transport and metabolism",
    "F": "nucleotide transport and metabolism",
    "H": "coenzyme transport and metabolism",
    "I": "lipid transport and metabolism",
    "P": "inorganic ion transport and metabolism",
    "Q": "secondary metabolites biosynthesis, transport and catabolism",
    "R": "general function prediction only",
    "S": "function unknown",
}

COLUMNS = ["protein_accession", "nuc_core", "cog_category", "cog_description",
           "preferred_name", "description", "ec", "kegg_ko", "pfams",
           "eggnog_ogs", "seed_ortholog", "evalue", "score"]


def strip_version(acc):
    return acc.rsplit(".", 1)[0] if "." in acc else acc


def clean(v):
    v = (v or "").strip().replace("\t", " ")
    return "" if v in ("-", "NA", "none") else v


def cog_words(cats):
    return "; ".join(COG_NAMES.get(ch, ch) for ch in cats if ch in COG_NAMES)


def field(f, i):
    return clean(f[i]) if i < len(f) else ""


def main():
    opener = gzip.open if str(SRC).endswith(".gz") else open
    n_in = n_out = 0
    with opener(SRC, "rt") as fh, open(OUT, "w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for line in fh:
            if line.startswith("#"):
                continue
            n_in += 1
            f = line.rstrip("\n").split("\t")
            if len(f) <= NAME:
                continue
            parts = f[Q].split("|")
            prot = parts[0].strip()
            if not prot:
                continue
            nuc = strip_version(parts[1].strip()) if len(parts) > 1 else ""
            cats = field(f, COG)
            row = [prot, nuc, cats, cog_words(cats), field(f, NAME), field(f, DESC),
                   field(f, EC), field(f, KO), field(f, PFAM), field(f, OGS),
                   field(f, SEED), field(f, EVALUE), field(f, SCORE)]
            out.write("\t".join(row) + "\n")
            n_out += 1
            if n_out % 1_000_000 == 0:
                print(f"[eggnog] {n_out:,} rows written", flush=True)
    print(f"[eggnog] read {n_in:,} annotation rows, wrote {n_out:,} -> {OUT}")


if __name__ == "__main__":
    main()
