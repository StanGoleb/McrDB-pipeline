"""Dereplicate the mcr plasmids before viral clustering.

vConTACT2 asks whether a sequence shares protein content with known phages. Run
on every mcr plasmid that question is asked thousands of times of what is
effectively the same plasmid: the large mcr replicons are near-identical copies
repeated across isolates, and 7,446 of them carry 1.1M proteins, sixty times the
viral run. Clustering the answer does not need the copies.

Each plasmid is reduced to the set of protein clusters it carries, and plasmids
whose sets agree at Jaccard >= 0.9 are represented by their longest member.

Input : data/results/vcontact_plasmid/plasmid_proteins.faa
        data/results/vcontact_plasmid/clust_cluster.tsv   (mmseqs easy-linclust)
Output: data/results/vcontact_plasmid/rep_proteins.faa
        data/results/vcontact_plasmid/gene2genome.csv
        data/results/vcontact_plasmid/derep_map.tsv
"""
import csv
import os
from collections import defaultdict
from pathlib import Path

VD = Path(os.environ["MGR_ROOT"]) / "data/results/vcontact_plasmid"
JACCARD = float(os.environ.get("DEREP_JACCARD", "0.9"))

member_to_cluster = {}
with open(VD / "clust_cluster.tsv") as fh:
    for line in fh:
        a = line.rstrip("\n").split("\t")
        if len(a) == 2:
            member_to_cluster[a[1]] = a[0]

sig = defaultdict(set)
length = defaultdict(int)
for pid, cl in member_to_cluster.items():
    contig = pid.rsplit("_", 1)[0]
    sig[contig].add(cl)
for c, s in sig.items():
    length[c] = len(s)
print(f"[derep] {len(sig):,} plasmids, {len(set(member_to_cluster.values())):,} protein clusters")

order = sorted(sig, key=lambda c: -len(sig[c]))
index = defaultdict(set)
for c in order:
    for cl in sig[c]:
        index[cl].add(c)

assigned = {}
reps = []
for c in order:
    if c in assigned:
        continue
    reps.append(c)
    assigned[c] = c
    cand = set()
    for cl in sig[c]:
        cand |= index[cl]
    for other in cand:
        if other in assigned:
            continue
        inter = len(sig[c] & sig[other])
        if inter and inter / (len(sig[c]) + len(sig[other]) - inter) >= JACCARD:
            assigned[other] = c
print(f"[derep] {len(reps):,} representatives at Jaccard >= {JACCARD}")

repset = set(reps)
rows, kept, keep = [], 0, False
with open(VD / "plasmid_proteins.faa") as fh, open(VD / "rep_proteins.faa", "w") as out:
    for line in fh:
        if line.startswith(">"):
            pid = line[1:].split()[0]
            keep = pid.rsplit("_", 1)[0] in repset
            if keep:
                out.write(">" + pid + "\n")
                rows.append((pid, pid.rsplit("_", 1)[0], "None"))
                kept += 1
        elif keep:
            out.write(line)

with open(VD / "gene2genome.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["protein_id", "contig_id", "keywords"])
    w.writerows(rows)

with open(VD / "derep_map.tsv", "w") as fh:
    fh.write("plasmid\trepresented_by\n")
    for c, r in sorted(assigned.items()):
        fh.write(f"{c}\t{r}\n")

print(f"[derep] wrote {kept:,} proteins for {len(repset):,} representative plasmids")
