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

With PROTEINS_DB set, only the contigs that protein table kept are grouped, so
the groups are built on the deduplicated set rather than filtered to it after
the fact. The functions are shared with the threshold sweep (stage 30), so the
sweep measures this grouping and not an approximation of it.

Outputs (data/results/neighborhoods):
  neighborhood_group_map.tsv   contig, assembly, group_id
  neighborhood_group_reps.tsv  group_id, contig, assembly, variant_size  (for clinker)
"""
import csv, os, re, sqlite3
from pathlib import Path
from collections import defaultdict

# How many variants of a group clinker draws. This is a rendering limit, not an
# analytical one: a figure with hundreds of stacked loci cannot be read. Every
# variant is still written to the variant map and counted, so the reported
# variant counts are complete.
REPS_PER_GROUP = int(os.environ.get("REPS_PER_GROUP", "30"))


def deduplicated_contigs(proteins_db):
    """Versionless accessions of the contigs the protein table kept.

    The flank table holds both copies of an INSDC/RefSeq twin pair. Grouping
    both would count every twinned context twice and let the twins decide which
    signature seeds a group, so only the contig each record kept is used.
    """
    con = sqlite3.connect(f"file:{proteins_db}?mode=ro", uri=True)
    return {re.sub(r"\.\d+$", "", n) for (n,) in con.execute(
        "SELECT DISTINCT src_nucleotide_accession FROM proteins") if n}


def load_signatures(clust, meta, keep=None):
    """Gene-family set per contig, collapsed into distinct signatures.

    Returns the signatures most common first, the contigs behind each, and the
    assembly of each contig. The mcr gene itself is not part of a signature.
    """
    g2c = {}
    with open(clust) as f:
        for line in f:
            a = line.rstrip("\n").split("\t")
            if len(a) == 2:
                g2c[a[1]] = a[0]

    contig_clusters = defaultdict(set)
    contig_asm = {}
    for x in csv.DictReader(open(meta), delimiter="\t"):
        if x["is_mcr"] == "1" or (keep is not None and x["nuc_core"] not in keep):
            continue
        c = g2c.get(x["gene"])
        if c:
            contig_clusters[x["nuc_core"]].add(c)
            contig_asm[x["nuc_core"]] = x["assembly"]

    sig_contigs = defaultdict(list)
    for nuc, s in contig_clusters.items():
        if s:
            sig_contigs[frozenset(s)].append(nuc)
    sigs = sorted(sig_contigs.keys(), key=lambda s: (-len(sig_contigs[s]), sorted(s)))
    return sigs, sig_contigs, contig_asm


def group_signatures(sigs, sig_contigs, threshold, verbose=True):
    """Greedy seeding by Jaccard, then complete-linkage merging of the seeds.

    Returns the groups as lists of signature indices, largest group first.
    """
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
        for j in sorted(cand):
            if assigned[j]:
                continue
            t = sigs[j]
            inter = len(s & t)
            if inter / (len(s) + len(t) - inter) >= threshold:
                members.append(j)
                assigned[j] = True
        groups.append(members)
    if verbose:
        print(f"groups before merging seeds: {len(groups)}")

    groups = merge_equivalent_groups(groups, sigs, threshold, verbose)
    groups.sort(key=lambda m: -sum(len(sig_contigs[sigs[k]]) for k in m))
    return groups


def merge_equivalent_groups(groups, sigs, threshold, verbose=True):
    """Merge groups whose seeds clear the threshold against each other.

    The greedy pass never tests one seed against another, so two groups can sit
    above the threshold and still be reported separately. Maximal cliques over
    the "above threshold" graph give the sets where every member is similar to
    every other; taking the largest cliques first, without reusing a group, keeps
    the merge unambiguous. Membership is decided by Jaccard against the seed, so
    the seed is also what the merge compares.
    """
    contents = [sigs[m[0]] for m in groups]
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
            if inter and inter / (len(s) + len(t_) - inter) >= threshold:
                adj[i].add(j)
                adj[j].add(i)
                edges += 1
    if verbose:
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
        for v in sorted(p - adj[pivot]):
            bron_kerbosch(r | {v}, p & adj[v], x & adj[v])
            p = p - {v}
            x = x | {v}

    bron_kerbosch(set(), set(adj), set())
    cliques.sort(key=lambda c: (-len(c), c))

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
    if verbose:
        print(f"merged {len(used)} groups into {len(merged_sets)}")
    return out


def main():
    nd = Path(os.environ["MCRDB_ROOT"]) / "data" / "results" / "neighborhoods"
    threshold = float(os.environ.get("NEIGHBOURHOOD_JACCARD", "0.5"))
    proteins_db = os.environ.get("PROTEINS_DB")
    keep = deduplicated_contigs(proteins_db) if proteins_db else None
    if keep is not None:
        print(f"restricted to {len(keep):,} deduplicated contigs from {proteins_db}")

    sigs, sig_contigs, contig_asm = load_signatures(
        str(nd / "flankseq" / "clust_cluster.tsv"), str(nd / "flankseq" / "flank_meta.tsv"), keep)
    print(f"contigs with a signature: {len(contig_asm):,}")
    print(f"distinct signatures: {len(sigs)}")
    groups = group_signatures(sigs, sig_contigs, threshold)
    print(f"groups: {len(groups)}")

    gmap = open(str(nd / "neighborhood_group_map.tsv"), "w")
    gmap.write("contig\tassembly\tgroup_id\n")
    greps = open(str(nd / "neighborhood_group_reps.tsv"), "w")
    greps.write("group_id\tcontig\tassembly\tvariant_size\tvariant_idx\n")
    vmap = open(str(nd / "neighborhood_variant_map.tsv"), "w")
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


if __name__ == "__main__":
    main()
