#!/usr/bin/env python3
"""Group mcr neighbourhoods into SIMILARITY groups from sequence orthologues, and
pick representative contigs per group (spanning its distinct variants) for a
per-group clinker figure.

Groups: greedy, seeded on the most common ortholog-set signatures; a signature
joins a seed if Jaccard(seed, sig) >= THRESHOLD. Each group is a common context
plus its close-but-not-identical variants.

Outputs (data/results/neighborhoods):
  neighborhood_group_map.tsv   contig, assembly, group_id
  neighborhood_group_reps.tsv  group_id, contig, assembly, variant_size  (for clinker)
"""
import csv, os
from pathlib import Path
from collections import defaultdict, Counter

ROOT = Path(os.environ["MGR_ROOT"])
ND = ROOT / "data" / "results" / "neighborhoods"

CLUST = str(ND / "flankseq" / "clust_cluster.tsv")
META = str(ND / "flankseq" / "flank_meta.tsv")
THRESHOLD = 0.5
REPS_PER_GROUP = 12

g2c = {}
with open(CLUST) as f:
    for line in f:
        a = line.rstrip("\n").split("\t")
        if len(a) == 2:
            g2c[a[1]] = a[0]

contig_clusters = defaultdict(set)
contig_asm = {}
for x in csv.DictReader(open(META), delimiter="\t"):
    if x["is_mcr"] == "1":
        continue
    c = g2c.get(x["gene"])
    if c:
        contig_clusters[x["nuc_core"]].add(c)
        contig_asm[x["nuc_core"]] = x["assembly"]

# distinct signatures -> list of contigs
sig_contigs = defaultdict(list)
for nuc, s in contig_clusters.items():
    if s:
        sig_contigs[frozenset(s)].append(nuc)
sigs = sorted(sig_contigs.keys(), key=lambda s: -len(sig_contigs[s]))
print(f"distinct signatures: {len(sigs)}")

# inverted index cluster -> signature indices (for candidate generation)
cl2sig = defaultdict(list)
for i, s in enumerate(sigs):
    for c in s:
        cl2sig[c].append(i)

assigned = [False] * len(sigs)
groups = []  # each: list of signature indices
for i, s in enumerate(sigs):
    if assigned[i]:
        continue
    # candidate signatures sharing >=1 cluster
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
        jac = inter / (len(s) + len(t) - inter)
        if jac >= THRESHOLD:
            members.append(j)
            assigned[j] = True
    groups.append(members)

groups.sort(key=lambda m: -sum(len(sig_contigs[sigs[k]]) for k in m))
print(f"groups: {len(groups)}")

gmap = open(str(ND / "neighborhood_group_map.tsv"), "w")
gmap.write("contig\tassembly\tgroup_id\n")
greps = open(str(ND / "neighborhood_group_reps.tsv"), "w")
greps.write("group_id\tcontig\tassembly\tvariant_size\tvariant_idx\n")
vmap = open(str(ND / "neighborhood_variant_map.tsv"), "w")
vmap.write("contig\tassembly\tgroup_id\tvariant_idx\n")
for gid, members in enumerate(groups):
    # variants of this group, biggest first; variant_idx is that rank
    variants = sorted(members, key=lambda k: -len(sig_contigs[sigs[k]]))
    for vidx, k in enumerate(variants):
        for nuc in sig_contigs[sigs[k]]:
            gmap.write(f"{nuc}\t{contig_asm.get(nuc,'')}\t{gid}\n")
            vmap.write(f"{nuc}\t{contig_asm.get(nuc,'')}\t{gid}\t{vidx}\n")
    for vidx, k in enumerate(variants[:REPS_PER_GROUP]):
        nuc = sig_contigs[sigs[k]][0]
        greps.write(f"{gid}\t{nuc}\t{contig_asm.get(nuc,'')}\t{len(sig_contigs[sigs[k]])}\t{vidx}\n")
gmap.close(); greps.close(); vmap.close()

sizes = [sum(len(sig_contigs[sigs[k]]) for k in m) for m in groups]
multi = sum(1 for m in groups if len(m) > 1)
print(f"groups with >1 variant: {multi}")
print(f"top group contig counts: {sorted(sizes, reverse=True)[:10]}")
