"""One row of the neighbourhood threshold sweep.

Runs the grouping of stage 28 - the same functions, imported from
group_neighborhoods.py - for one combination of clustering identity and
grouping threshold, and appends the counts. With PROTEINS_DB set it groups the
same deduplicated contigs stage 28 does, so the row at identity 0.5 and Jaccard
0.5 reproduces the database.
"""
import os
from pathlib import Path

from group_neighborhoods import deduplicated_contigs, group_signatures, load_signatures

ROOT = Path(os.environ["MCRDB_ROOT"])
META = str(ROOT / "data/results/neighborhoods/flankseq/flank_meta.tsv")
CLUST = os.environ["CLUST"]
JACCARD = float(os.environ["JACCARD"])
ID_VAL = os.environ["ID_VAL"]
OUT = os.environ["SWEEP_OUT"]
PROTEINS_DB = os.environ.get("PROTEINS_DB")

keep = deduplicated_contigs(PROTEINS_DB) if PROTEINS_DB else None
sigs, sig_contigs, contig_asm = load_signatures(CLUST, META, keep)
groups = group_signatures(sigs, sig_contigs, JACCARD, verbose=False)
families = set().union(*sigs) if sigs else set()
multi = sum(1 for m in groups if len(m) > 1)

with open(OUT, "a") as fh:
    fh.write(f"{ID_VAL}\t0.8\t{JACCARD}\t{len(contig_asm)}\t{len(families)}\t{len(sigs)}"
             f"\t{len(groups)}\t{multi}\n")
print(f"[sweep] id={ID_VAL} jac={JACCARD}: {len(contig_asm):,} contigs, {len(families):,} gene families, "
      f"{len(sigs):,} arrangements, {len(groups):,} groups, {multi:,} with more than one arrangement")
