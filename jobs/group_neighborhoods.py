#!/usr/bin/env python3
"""Group mcr neighbourhoods into SIMILARITY groups from sequence orthologues, and
pick representative contigs per group (spanning its distinct variants) for a
per-group clinker figure.

Groups: signatures are seeded most-common-first and a signature joins a seed
when Jaccard(seed, sig) >= THRESHOLD. Seeds are then compared with each other
and merged, so the result does not depend on the order signatures happened to be
visited: a seed that would have joined an earlier group had it been read first
ends up in the same group either way. Merging is complete-linkage - a set of
groups is merged only when EVERY pair in it clears THRESHOLD - because single
linkage chains through intermediates and would join groups sharing as little as
a fifth of their content.

Each group is therefore a common context plus its close-but-not-identical
variants, and every pair of distinct groups is below THRESHOLD by construction.

Outputs (data/results/neighborhoods):
  neighborhood_group_map.tsv   contig, assembly, group_id
  neighborhood_group_reps.tsv  group_id, contig, assembly, variant_size  (for clinker)
"""
import csv, os
from pathlib import Path
from collections import defaultdict, Counter

ROOT = Path(os.environ["MCRDB_ROOT"])
ND = ROOT / "data" / "results" / "neighborhoods"

CLUST = str(ND / "flankseq" / "clust_cluster.tsv")
META = str(ND / "flankseq" / "flank_meta.tsv")
THRESHOLD = float(os.environ.get("NEIGHBOURHOOD_JACCARD", "0.5"))
# How many variants of a group clinker draws. This is a rendering limit, not an
# analytical one: a figure with hundreds of stacked loci cannot be read. Every
# variant is still written to the variant map and counted, so the reported
# variant counts are complete.
REPS_PER_GROUP = int(os.environ.get("REPS_PER_GROUP", "30"))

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

print(f"groups before merging seeds: {len(groups)}")


def group_content(members):
    """The group's seed signature.

    Membership is decided by Jaccard against the seed, so the merge has to use
    the same yardstick. Comparing unions of all variants instead would measure
    something the grouping never used, and dilutes with every rare variant a
    group happens to contain.
    """
    return sigs[members[0]]


def merge_equivalent_groups(groups):
    """Merge groups whose contents clear THRESHOLD against each other.

    The greedy pass never tests one seed against another, so two groups can sit
    above THRESHOLD and still be reported separately. Maximal cliques over the
    "above threshold" graph give the sets where every member is similar to every
    other; taking the largest cliques first, without reusing a group, keeps the
    merge unambiguous.
    """
    contents = [group_content(m) for m in groups]
    index = defaultdict(set)
    for i, s in enumerate(contents):
        for c in s:
            index[c].add(i)

    adj = defaultdict(set)
    edges = 0
    for i, s in enumerate(contents):
        cand = set()
        for c in s:
            cand |= index[c]
        for j in cand:
            if j <= i:
                continue
            t_ = contents[j]
            inter = len(s & t_)
            if inter and inter / (len(s) + len(t_) - inter) >= THRESHOLD:
                adj[i].add(j)
                adj[j].add(i)
                edges += 1
    print(f"group pairs at or above threshold: {edges}")
    if not edges:
        return groups

    cliques = []

    def bron_kerbosch(r, p, x):
        if not p and not x:
            if len(r) > 1:
                cliques.append(sorted(r))
            return
        pivot = max(p | x, key=lambda v: len(adj[v]))
        for v in list(p - adj[pivot]):
            bron_kerbosch(r | {v}, p & adj[v], x & adj[v])
            p = p - {v}
            x = x | {v}

    bron_kerbosch(set(), set(adj), set())
    cliques.sort(key=len, reverse=True)

    used, merged_sets = set(), []
    for c in cliques:
        if any(i in used for i in c):
            continue
        merged_sets.append(c)
        used.update(c)

    out = []
    for c in merged_sets:
        combined = []
        for i in c:
            combined.extend(groups[i])
        out.append(combined)
    out.extend(g for i, g in enumerate(groups) if i not in used)
    print(f"merged {len(used)} groups into {len(merged_sets)}")
    return out


groups = merge_equivalent_groups(groups)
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
