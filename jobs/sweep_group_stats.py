"""One row of the neighbourhood threshold sweep.

Repeats what stage 23b does - orthologue sets per locus, identical sets collapsed
to arrangements, arrangements grouped greedily by Jaccard - for one combination
of clustering identity and grouping threshold, and appends the counts.
"""
import csv
import os
from collections import defaultdict
from pathlib import Path

ROOT = Path(os.environ["MCRDB_ROOT"])
ND = ROOT / "data/results/neighborhoods"
CLUST = os.environ["CLUST"]
JACCARD = float(os.environ["JACCARD"])
ID_VAL = os.environ["ID_VAL"]
OUT = os.environ["SWEEP_OUT"]
META = str(ND / "flankseq" / "flank_meta.tsv")

g2c = {}
with open(CLUST) as f:
    for line in f:
        a = line.rstrip("\n").split("\t")
        if len(a) == 2:
            g2c[a[1]] = a[0]

contig_clusters = defaultdict(set)
for x in csv.DictReader(open(META), delimiter="\t"):
    if x["is_mcr"] == "1":
        continue
    c = g2c.get(x["gene"])
    if c:
        contig_clusters[x["nuc_core"]].add(c)

sig_contigs = defaultdict(list)
for nuc, s in contig_clusters.items():
    if s:
        sig_contigs[frozenset(s)].append(nuc)
sigs = sorted(sig_contigs.keys(), key=lambda s: -len(sig_contigs[s]))

cl2sig = defaultdict(list)
for i, s in enumerate(sigs):
    for c in s:
        cl2sig[c].append(i)

assigned = [False] * len(sigs)
groups = []
for i, s in enumerate(sigs):
    if assigned[i]:
        continue
    cand = set()
    for c in s:
        cand.update(cl2sig[c])
    members = [i]
    assigned[i] = True
    for j in cand:
        if assigned[j]:
            continue
        t = sigs[j]
        inter = len(s & t)
        if inter / (len(s) + len(t) - inter) >= JACCARD:
            members.append(j)
            assigned[j] = True
    groups.append(members)

multi = sum(1 for m in groups if len(m) > 1)
with open(OUT, "a") as fh:
    fh.write(f"{ID_VAL}\t0.8\t{JACCARD}\t{len(set(g2c.values()))}\t{len(sigs)}\t{len(groups)}\t{multi}\n")
print(f"[sweep] id={ID_VAL} jac={JACCARD}: {len(sigs)} arrangements, {len(groups)} groups, {multi} multi-variant")
