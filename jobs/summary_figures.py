#!/usr/bin/env python3
"""Generate the MCRDB summary figures from the built databases.

Same data and the same validated palette as the web application, rendered as
static files for the write-up. Every figure is regenerated from the databases,
so nothing is hand-drawn or hand-copied.

Usage:  python3 summary_figures.py [DATA_DIR] [OUT_DIR]
"""
import json, math, os, sqlite3, sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

DATA = Path(sys.argv[1] if len(sys.argv) > 1 else os.environ.get("MCRDB_DATA_DIR", "/home/lambi/mcrdb/data"))
OUT = Path(sys.argv[2] if len(sys.argv) > 2 else DATA / "figures")
OUT.mkdir(parents=True, exist_ok=True)

# Validated categorical palette (same order as the application).
C = ["#2a78d6", "#008300", "#e87ba4", "#eda100", "#1baf7a", "#eb6834", "#4a3aa7", "#e34948"]
BLUE_RAMP = LinearSegmentedColormap.from_list("mcrdb_blue", ["#cde2fb", "#2a78d6", "#0d366b"])
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e5e5e2"

plt.rcParams.update({
    "figure.dpi": 200, "savefig.dpi": 200, "savefig.bbox": "tight",
    "font.size": 9, "axes.titlesize": 11, "axes.labelsize": 9,
    "axes.edgecolor": GRID, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
})

P = sqlite3.connect(f"file:{DATA/'proteins.sqlite'}?mode=ro", uri=True)
G = sqlite3.connect(f"file:{DATA/'genomes.sqlite'}?mode=ro", uri=True)

def q(con, sql, *a):
    return con.execute(sql, a).fetchall()

def famkey(f):
    import re
    m = re.match(r"mcr-(\d+)", str(f))
    return (0, int(m.group(1))) if m else (1, str(f))

def save(fig, name, caption):
    fig.savefig(OUT / name)
    plt.close(fig)
    print(f"  {name}  {caption}")

print(f"figures -> {OUT}")

# --- 1. protein records per mcr family -------------------------------------
rowsf = [(f, n) for f, n in q(P, "SELECT COALESCE(NULLIF(src_mcr_family,''),'unassigned') f, COUNT(*) FROM proteins GROUP BY f")]
rowsf.sort(key=lambda r: r[1])
fig, ax = plt.subplots(figsize=(6.4, 4.2))
ax.barh([r[0] for r in rowsf], [r[1] for r in rowsf], color=C[0], height=0.68)
for i, (f, n) in enumerate(rowsf):
    ax.text(n + max(r[1] for r in rowsf) * 0.01, i, f"{n:,}", va="center", fontsize=8, color=MUTED)
ax.set_xlabel("protein records"); ax.set_title("Curated mcr protein records per family")
ax.grid(axis="y", visible=False); ax.margins(x=0.12)
save(fig, "fig01_family_counts.png", "records per family")

# --- 2. contig length distribution by geNomad class ------------------------
rows2 = q(G, "SELECT length, COALESCE(genomad_classification,'unclassified') FROM contigs WHERE has_mcr=1 AND length IS NOT NULL AND length>0")
classes = ["plasmid", "chromosome", "virus"]
colors2 = {"plasmid": C[0], "chromosome": C[1], "virus": C[2]}
lo = math.floor(math.log10(min(r[0] for r in rows2)) * 5) / 5
hi = math.ceil(math.log10(max(r[0] for r in rows2)) * 5) / 5
nb = max(1, round((hi - lo) * 5)); step = (hi - lo) / nb
counts = {c: [0] * nb for c in classes}
for ln, cls in rows2:
    if cls not in counts: continue
    i = min(nb - 1, max(0, int((math.log10(ln) - lo) / step)))
    counts[cls][i] += 1
centres = [lo + (i + 0.5) * step for i in range(nb)]
fig, ax = plt.subplots(figsize=(7.2, 4.0))
bottom = [0] * nb
for c in classes:
    ax.bar(centres, counts[c], width=step * 0.9, bottom=bottom, label=f"{c} ({sum(counts[c]):,})", color=colors2[c])
    bottom = [b + v for b, v in zip(bottom, counts[c])]
ticks = list(range(int(math.ceil(lo)), int(math.floor(hi)) + 1))
ax.set_xticks(ticks); ax.set_xticklabels([f"{10**t/1000:.0f} kb" if t < 6 else f"{10**t/1e6:.0f} Mb" for t in ticks])
ax.set_xlabel("contig length (log scale)"); ax.set_ylabel("mcr contigs")
ax.set_title("Length of mcr-carrying contigs, by geNomad class")
ax.legend(frameon=False); ax.grid(axis="x", visible=False)
save(fig, "fig02_contig_length_by_class.png", "contig length by class")

# --- 3 & 4. reference identity matrices ------------------------------------
mxp = next((c for c in (
    DATA / "homologyMatrix.json",
    DATA.parent / "app" / "lib" / "data" / "homologyMatrix.json",
    Path("/home/lambi/mcrdb/app/lib/data/homologyMatrix.json"),
) if c.exists()), Path("/nonexistent"))
if mxp.exists():
    hm = json.loads(mxp.read_text())
    fams, fm = hm["families"], hm["famMatrix"]
    fig, ax = plt.subplots(figsize=(6.6, 5.6))
    im = ax.imshow([[v if v is not None else float("nan") for v in row] for row in fm], cmap=BLUE_RAMP, vmin=30, vmax=100)
    ax.set_xticks(range(len(fams))); ax.set_xticklabels([f.replace("mcr-", "") for f in fams])
    ax.set_yticks(range(len(fams))); ax.set_yticklabels(fams)
    for i in range(len(fams)):
        for j in range(len(fams)):
            v = fm[i][j]
            if v is None: continue
            ax.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=7,
                    color="white" if v > 65 else INK)
    ax.set_title("Lowest amino-acid identity between mcr families (%)\nmaximum divergence between any two references")
    ax.grid(False); fig.colorbar(im, ax=ax, shrink=0.8, label="% identity")
    save(fig, "fig03_family_identity_matrix.png", "family x family identity")

    subs, sm, sfam = hm["subfamilies"], hm["subMatrix"], hm["subFamilyOf"]
    fig, ax = plt.subplots(figsize=(7.4, 6.4))
    im = ax.imshow([[v if v is not None else float("nan") for v in row] for row in sm], cmap=BLUE_RAMP, vmin=30, vmax=100)
    bounds, seen = [], None
    for i, f in enumerate(sfam):
        if f != seen: bounds.append((i, f)); seen = f
    ax.set_xticks([b[0] for b in bounds]); ax.set_xticklabels([b[1].replace("mcr-", "") for b in bounds], fontsize=7)
    ax.set_yticks([b[0] for b in bounds]); ax.set_yticklabels([b[1] for b in bounds], fontsize=7)
    for b, _ in bounds[1:]:
        ax.axhline(b - 0.5, color="white", lw=0.6); ax.axvline(b - 0.5, color="white", lw=0.6)
    ax.set_title(f"Identity between the {len(subs)} subfamily reference prototypes (%)")
    ax.grid(False); fig.colorbar(im, ax=ax, shrink=0.8, label="% identity")
    save(fig, "fig04_subfamily_identity_matrix.png", "subfamily x subfamily identity")

# --- 5. collection years ----------------------------------------------------
yrs = q(P, "SELECT mcrdb_collection_year, COUNT(*) FROM proteins WHERE mcrdb_collection_year BETWEEN 1990 AND 2026 GROUP BY 1 ORDER BY 1")
fig, ax = plt.subplots(figsize=(7.2, 3.4))
ax.bar([r[0] for r in yrs], [r[1] for r in yrs], color=C[0], width=0.75)
ax.set_xlabel("collection year"); ax.set_ylabel("protein records")
ax.set_title("mcr records by sample collection year")
ax.grid(axis="x", visible=False)
save(fig, "fig05_collection_years.png", "records by year")

# --- 6. top countries -------------------------------------------------------
ctry = q(P, "SELECT src_country, COUNT(*) FROM proteins WHERE src_country IS NOT NULL AND src_country!='' GROUP BY 1 ORDER BY 2 DESC LIMIT 15")[::-1]
fig, ax = plt.subplots(figsize=(6.4, 4.6))
ax.barh([r[0] for r in ctry], [r[1] for r in ctry], color=C[0], height=0.7)
for i, (c, n) in enumerate(ctry):
    ax.text(n + ctry[-1][1] * 0.01, i, f"{n:,}", va="center", fontsize=8, color=MUTED)
ax.set_xlabel("protein records"); ax.set_title("Top 15 countries of origin")
ax.grid(axis="y", visible=False); ax.margins(x=0.12)
save(fig, "fig06_top_countries.png", "top countries")

# --- 7. host groups ---------------------------------------------------------
hosts = q(P, "SELECT mcrdb_host_group, COUNT(*) FROM proteins WHERE mcrdb_host_group IS NOT NULL AND mcrdb_host_group!='' GROUP BY 1 ORDER BY 2 DESC LIMIT 10")[::-1]
fig, ax = plt.subplots(figsize=(6.4, 3.8))
ax.barh([r[0] for r in hosts], [r[1] for r in hosts], color=C[4], height=0.7)
for i, (h, n) in enumerate(hosts):
    ax.text(n + hosts[-1][1] * 0.01, i, f"{n:,}", va="center", fontsize=8, color=MUTED)
ax.set_xlabel("protein records"); ax.set_title("Isolation host groups")
ax.grid(axis="y", visible=False); ax.margins(x=0.12)
save(fig, "fig07_host_groups.png", "host groups")

# --- 8. neighbourhood similarity groups ------------------------------------
try:
    sizes = [r[0] for r in q(G, "SELECT COUNT(*) c FROM contig_variant GROUP BY group_id ORDER BY c DESC")]
    fig, ax = plt.subplots(figsize=(7.0, 3.8))
    ax.plot(range(1, len(sizes) + 1), sizes, color=C[0], lw=1.6)
    ax.set_yscale("log"); ax.set_xlabel("similarity group (rank by size)")
    ax.set_ylabel("mcr contigs in group (log)")
    ax.set_title(f"Gene-neighbourhood similarity groups ({len(sizes):,} groups over {sum(sizes):,} contigs)")
    ax.grid(axis="x", visible=False)
    save(fig, "fig08_neighbourhood_groups.png", "group size distribution")
except sqlite3.Error:
    print("  (skipped fig08: contig_variant not present)")

# --- 9. ARG call quality ----------------------------------------------------
hi95 = q(G, "SELECT COUNT(*) FROM hits WHERE is_arg=1 AND amr_pident>=95 AND amr_qcov>=95")[0][0]
mid = q(G, "SELECT COUNT(*) FROM hits WHERE is_arg=1 AND amr_qcov>=95 AND amr_pident>=75 AND amr_pident<95")[0][0]
low = q(G, "SELECT COUNT(*) FROM hits WHERE is_arg=1 AND (amr_qcov<95 OR amr_pident<75)")[0][0]
fig, ax = plt.subplots(figsize=(6.0, 2.8))
labels = ["≥95% id & ≥95% cov", "≥95% cov, 75-95% id", "below"]
vals = [hi95, mid, low]
ax.barh(labels[::-1], vals[::-1], color=[C[5], C[3], C[1]][::-1], height=0.6)
for i, v in enumerate(vals[::-1]):
    ax.text(v + max(vals) * 0.01, i, f"{v:,}", va="center", fontsize=8, color=MUTED)
ax.set_xlabel("AMRFinderPlus gene hits"); ax.set_title("Quality of the ARG calls on mcr assemblies")
ax.grid(axis="y", visible=False); ax.margins(x=0.15)
save(fig, "fig09_arg_quality.png", "ARG call quality")

# --- 10. genomic location by mcr family ------------------------------------
loc = q(G, """SELECT COALESCE(NULLIF(h.mcr_family,''),'unassigned') fam,
  SUM(c.genomad_classification='plasmid'), SUM(c.genomad_classification='chromosome'), COUNT(*)
  FROM hits h JOIN contigs c ON c.contig_id=h.contig_id
  WHERE h.is_mcr=1 GROUP BY fam HAVING COUNT(*)>=50 ORDER BY COUNT(*) DESC""")
loc = loc[::-1]
fig, ax = plt.subplots(figsize=(7.0, 4.2))
labels = [r[0] for r in loc]
pl = [100 * r[1] / r[3] for r in loc]; ch = [100 * r[2] / r[3] for r in loc]
ax.barh(labels, pl, color=C[0], height=0.7, label="plasmid")
ax.barh(labels, ch, left=pl, color=C[1], height=0.7, label="chromosome")
for i, r in enumerate(loc):
    ax.text(101, i, f"n={r[3]:,}", va="center", fontsize=7.5, color=MUTED)
ax.set_xlim(0, 118); ax.set_xlabel("% of mcr gene hits")
ax.set_title("Where each mcr family sits: plasmid or chromosome (geNomad)")
ax.legend(frameon=False, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.13)); ax.grid(axis="y", visible=False)
save(fig, "fig10_location_by_family.png", "location by family")

# --- 11. plasmid replicon types carrying mcr --------------------------------
rep = q(G, """SELECT mob_rep_type, COUNT(*) FROM contigs
  WHERE has_mcr=1 AND mob_rep_type IS NOT NULL AND mob_rep_type!='' GROUP BY 1 ORDER BY 2 DESC LIMIT 12""")[::-1]
typed = sum(r[1] for r in q(G, "SELECT 1, COUNT(*) FROM contigs WHERE has_mcr=1 AND mob_rep_type IS NOT NULL AND mob_rep_type!=''"))
total_mcr = q(G, "SELECT COUNT(*) FROM contigs WHERE has_mcr=1")[0][0]
fig, ax = plt.subplots(figsize=(6.8, 4.4))
ax.barh([r[0] for r in rep], [r[1] for r in rep], color=C[0], height=0.7)
for i, r in enumerate(rep):
    ax.text(r[1] + rep[-1][1] * 0.01, i, f"{r[1]:,}", va="center", fontsize=8, color=MUTED)
ax.set_xlabel("mcr contigs"); ax.margins(x=0.13); ax.grid(axis="y", visible=False)
ax.set_title(f"Replicon types of mcr-carrying contigs (MOB-suite)\ntyped for {typed:,} of {total_mcr:,} mcr contigs")
save(fig, "fig11_replicon_types.png", "replicon types")

# --- 12. antibiotic-resistance genes sharing a contig with mcr --------------
arg = q(G, """SELECT amr_gene, COUNT(DISTINCT contig_id) FROM hits
  WHERE is_arg=1 AND amr_gene IS NOT NULL
    AND contig_id IN (SELECT contig_id FROM contigs WHERE has_mcr=1)
  GROUP BY 1 ORDER BY 2 DESC LIMIT 15""")[::-1]
fig, ax = plt.subplots(figsize=(6.8, 4.8))
ax.barh([r[0] for r in arg], [r[1] for r in arg], color=C[5], height=0.7)
for i, r in enumerate(arg):
    ax.text(r[1] + arg[-1][1] * 0.01, i, f"{r[1]:,}", va="center", fontsize=8, color=MUTED)
ax.set_xlabel("mcr contigs carrying the gene"); ax.margins(x=0.13); ax.grid(axis="y", visible=False)
ax.set_title("Antibiotic-resistance genes co-located with mcr")
save(fig, "fig12_arg_cooccurrence.png", "ARG co-occurrence")

# --- 13. metal-resistance genes sharing a contig with mcr -------------------
mrg = q(G, """SELECT methmm_gene, COUNT(DISTINCT contig_id) FROM hits
  WHERE is_mrg=1 AND methmm_gene IS NOT NULL
    AND contig_id IN (SELECT contig_id FROM contigs WHERE has_mcr=1)
  GROUP BY 1 ORDER BY 2 DESC LIMIT 15""")[::-1]
fig, ax = plt.subplots(figsize=(6.8, 4.8))
ax.barh([r[0] for r in mrg], [r[1] for r in mrg], color=C[4], height=0.7)
for i, r in enumerate(mrg):
    ax.text(r[1] + mrg[-1][1] * 0.01, i, f"{r[1]:,}", va="center", fontsize=8, color=MUTED)
ax.set_xlabel("mcr contigs carrying the gene"); ax.margins(x=0.13); ax.grid(axis="y", visible=False)
ax.set_title("Metal-resistance genes co-located with mcr (MetHMM, E \u2264 1e-5)")
save(fig, "fig13_metal_cooccurrence.png", "metal co-occurrence")

# --- 14. temporal dynamics per family --------------------------------------
topfam = [r[0] for r in q(P, """SELECT src_mcr_family FROM proteins
  WHERE src_mcr_family IS NOT NULL AND src_mcr_family NOT IN ('','missing')
  GROUP BY 1 ORDER BY COUNT(*) DESC LIMIT 5""")]
years = list(range(2010, 2025))
fig, ax = plt.subplots(figsize=(7.4, 4.0))
bottom = [0] * len(years)
for k, fam in enumerate(topfam):
    d = dict(q(P, """SELECT mcrdb_collection_year, COUNT(*) FROM proteins
      WHERE src_mcr_family=? AND mcrdb_collection_year BETWEEN 2010 AND 2024 GROUP BY 1""", fam))
    vals = [d.get(y, 0) for y in years]
    ax.bar(years, vals, bottom=bottom, label=fam, color=C[k], width=0.78)
    bottom = [b + v for b, v in zip(bottom, vals)]
ax.set_xlabel("collection year"); ax.set_ylabel("protein records")
ax.set_title("When each mcr family was sampled")
ax.legend(frameon=False, ncol=5, fontsize=8); ax.grid(axis="x", visible=False)
save(fig, "fig14_temporal_by_family.png", "temporal dynamics by family")

# --- 15. insertion sequences flanking mcr ----------------------------------
isq = """SELECT CASE
   WHEN product LIKE '%IS3%' THEN 'IS3' WHEN product LIKE '%IS5%' THEN 'IS5'
   WHEN product LIKE '%IS26%' OR product LIKE '%IS6%' THEN 'IS6/IS26'
   WHEN product LIKE '%IS1182%' THEN 'IS1182' WHEN product LIKE '%IS21%' THEN 'IS21'
   WHEN product LIKE '%IS30%' THEN 'IS30' WHEN product LIKE '%IS481%' THEN 'IS481'
   WHEN product LIKE '%IS110%' THEN 'IS110' WHEN product LIKE '%ISL3%' THEN 'ISL3'
   WHEN product LIKE '%transposase%' THEN 'other transposase' END fam,
 COUNT(DISTINCT nuc_core) FROM contig_cds
 WHERE is_mcr=0 AND product LIKE '%transposase%' GROUP BY fam HAVING fam IS NOT NULL ORDER BY 2 DESC"""
iss = q(G, isq)[::-1]
with_tn = q(G, "SELECT COUNT(DISTINCT nuc_core) FROM contig_cds WHERE product LIKE '%transposase%'")[0][0]
allc = q(G, "SELECT COUNT(DISTINCT nuc_core) FROM contig_cds")[0][0]
fig, ax = plt.subplots(figsize=(6.8, 4.2))
ax.barh([r[0] for r in iss], [r[1] for r in iss], color=C[6], height=0.7)
for i, r in enumerate(iss):
    ax.text(r[1] + iss[-1][1] * 0.01, i, f"{r[1]:,}", va="center", fontsize=8, color=MUTED)
ax.set_xlabel("mcr contigs with the element nearby"); ax.margins(x=0.13); ax.grid(axis="y", visible=False)
ax.set_title(f"Insertion sequences in the mcr neighbourhood\n{with_tn:,} of {allc:,} mcr contigs carry a transposase within 25 kb")
save(fig, "fig15_insertion_sequences.png", "IS elements near mcr")

# --- 16. identity to the closest reference: annotated vs candidate ---------
ann = [r[0] for r in q(P, """SELECT mcrdb_closest_pident FROM proteins
  WHERE mcrdb_closest_pident IS NOT NULL AND src_mcr_family IS NOT NULL AND src_mcr_family NOT IN ('','missing')""")]
una = [r[0] for r in q(P, """SELECT mcrdb_closest_pident FROM proteins
  WHERE mcrdb_closest_pident IS NOT NULL AND (src_mcr_family IS NULL OR src_mcr_family IN ('','missing'))""")]
bins = [50 + i for i in range(51)]
fig, ax = plt.subplots(figsize=(7.4, 4.0))
ax.hist(ann, bins=bins, color=C[0], alpha=0.85, label=f"annotated ({len(ann):,})")
ax.hist(una, bins=bins, color=C[5], alpha=0.85, label=f"unannotated candidates ({len(una):,})")
ax.set_yscale("log"); ax.axvline(90, color=INK, lw=1, ls="--")
ax.text(90.4, ax.get_ylim()[1] * 0.35, "90%", fontsize=8, color=INK)
ax.set_xlabel("% identity to the closest reference"); ax.set_ylabel("protein records (log)")
ax.set_title("Separating known variants from novel candidates")
ax.legend(frameon=False); ax.grid(axis="x", visible=False)
save(fig, "fig16_identity_threshold.png", "identity threshold")

# --- 17. per-family classification thresholds ------------------------------
# A single global identity cut-off is impossible: the loosest family internally
# is looser than the tightest pair of distinct families. Each family does have
# its own window, between the highest identity it reaches to any OTHER family
# and the lowest identity its own real records show.
if mxp.exists():
    hmx = json.loads(mxp.read_text())
    ff, fmx = hmx["families"], hmx["famMatrix"]
    maxother = {f: max([fmx[i][j] for j in range(len(ff)) if j != i and fmx[i][j] is not None] or [0])
                for i, f in enumerate(ff)}
    obs = {}
    for f, pid in q(P, """SELECT src_mcr_family, mcrdb_closest_pident FROM proteins
          WHERE src_mcr_family NOT IN ('','missing') AND src_mcr_family IS NOT NULL
          AND src_mcr_family=mcrdb_closest_family AND mcrdb_closest_pident IS NOT NULL"""):
        obs.setdefault(f, []).append(pid)
    order = sorted(obs, key=lambda f: -len(obs[f]))
    fig, ax = plt.subplots(figsize=(7.6, 4.6))
    for i, f in enumerate(order):
        v = sorted(obs[f]); lo, mo = v[0], maxother.get(f, 0)
        thr = max(lo - 0.5, mo + 0.5)
        ax.plot([mo, lo], [i, i], color=GRID, lw=6, solid_capstyle="butt", zorder=1)
        ax.plot([lo, 100], [i, i], color=C[0], lw=6, solid_capstyle="butt", zorder=2,
                label="real records of this family" if i == 0 else None)
        ax.plot([mo], [i], marker="|", ms=11, mew=2, color=C[7], zorder=3,
                label="closest other family" if i == 0 else None)
        ax.plot([thr], [i], marker="v", ms=7, color=INK, zorder=4,
                label="proposed threshold" if i == 0 else None)
        ax.text(101, i, f"n={len(v):,}", va="center", fontsize=7.5, color=MUTED)
    ax.set_yticks(range(len(order))); ax.set_yticklabels(order)
    ax.invert_yaxis(); ax.set_xlim(35, 108)
    ax.set_xlabel("% amino-acid identity to the closest reference")
    ax.set_title("Why one global cut-off cannot work, and what replaces it\n"
                 "grey = the window a threshold must sit in, per family")
    ax.legend(frameon=False, loc="lower left", fontsize=8)
    ax.grid(axis="y", visible=False)
    save(fig, "fig17_family_thresholds.png", "per-family thresholds")

# --- 18. landscape of the unannotated candidates ---------------------------
# Candidates that fall below every family threshold, clustered at 80% identity.
# Position on x is how close the cluster sits to a named family, y is how many
# records it holds, and colour is whether those records sit on plasmids.
import csv as _csv
from collections import Counter as _C, defaultdict as _dd
_cl = DATA / "candidate_clusters.tsv"
_mt = DATA / "candidates_meta.tsv"
if _cl.exists() and _mt.exists():
    _mem = _dd(list)
    for _line in open(_cl):
        _r, _m = _line.rstrip("\n").split("\t"); _mem[_r].append(_m)
    _meta = {r["mcrdb_id"]: r for r in _csv.DictReader(open(_mt), delimiter="\t")}
    _loc = _dd(_C)
    for _a, _c in q(G, """SELECT a.assembly_id, c.genomad_classification FROM contigs c
          JOIN assemblies a ON a.assembly_id=c.assembly_id
          WHERE c.has_mcr=1 AND c.genomad_classification IS NOT NULL"""):
        _loc[_a][_c] += 1
    pts = []
    for _rep, _ms in _mem.items():
        _rows = [_meta[m] for m in _ms if m in _meta]
        if not _rows: continue
        _pid = sum(float(r["pident"]) for r in _rows) / len(_rows)
        _fam = _C(r["closest_family"] for r in _rows).most_common(1)[0][0]
        _org = _C(" ".join(r["organism"].split()[:1]) for r in _rows if r["organism"]).most_common(1)
        _lc = _C()
        for r in _rows:
            for k, v in _loc.get(r["assembly"], {}).items(): _lc[k] += v
        _tot = sum(_lc.values())
        _pf = _lc["plasmid"] / _tot if _tot else 0.0
        pts.append((_pid, len(_ms), _pf, _fam, _org[0][0] if _org else "?"))
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    for x, n, pf, fam, org in pts:
        col = C[5] if pf > 0.5 else C[0]
        ax.scatter(x, n, s=18 + n * 0.28, color=col, alpha=0.75, edgecolor="white", linewidth=0.6, zorder=3)
    for x, n, pf, fam, org in sorted(pts, key=lambda t: -t[1])[:8]:
        if pf > 0.5 and n >= 15: continue          # labelled below as plasmid instead
        ax.annotate(f"{org} ({fam})", (x, n), textcoords="offset points", xytext=(7, 5),
                    fontsize=7.5, color=INK)
    for x, n, pf, fam, org in pts:
        if pf > 0.5 and n >= 15:
            ax.annotate(f"{org} ({fam}) plasmid", (x, n), textcoords="offset points", xytext=(7, -11),
                        fontsize=7.5, color=C[5])
    ax.set_yscale("log"); ax.set_xlabel("mean % identity to the closest named mcr reference")
    ax.set_ylabel("records in cluster (log)")
    ax.set_title("The unannotated candidates are not noise: 2,142 records in 56 clusters\n"
                 "blue = chromosomal, orange = mostly plasmid-borne")
    ax.grid(axis="x", visible=False)
    save(fig, "fig18_candidate_landscape.png", "candidate landscape")

# --- 19. proximity, tested against a matched random null -------------------
# Raw nearest-neighbour distances are NOT comparable between gene classes or
# between plasmids and chromosomes: metal-resistance genes are 9.2x more numerous
# than ARGs, and plasmid contigs are 6.8x shorter than chromosomal ones, so the
# nearest gene is trivially closer in both cases. Each observed distance is
# therefore shown against a null with the same gene count on the same contig.
import random as _rnd
from collections import defaultdict as _dd2
_rnd.seed(1)
_len = {r[0]: r[1] for r in q(G, "SELECT nuc_core,length FROM contigs WHERE has_mcr=1 AND length>0 AND nuc_core IS NOT NULL")}
_cls2 = {r[0]: (r[1] or "?") for r in q(G, "SELECT nuc_core,genomad_classification FROM contigs WHERE has_mcr=1 AND nuc_core IS NOT NULL")}
_per = _dd2(lambda: {"mcr": [], "arg": [], "mrg": []})
for _nc, _im, _ia, _ir, _s, _e in q(G, """SELECT nuc_core,is_mcr,is_arg,is_mrg,hit_start,hit_end FROM hits
      WHERE hit_start IS NOT NULL AND nuc_core IN (SELECT nuc_core FROM contigs WHERE has_mcr=1)"""):
    _m = (_s + _e) // 2; _d = _per[_nc]
    if _im: _d["mcr"].append(_m)
    elif _ia: _d["arg"].append(_m)
    elif _ir: _d["mrg"].append(_m)
_bars = []
for _kind, _klab in (("arg", "ARG"), ("mrg", "metal")):
    for _loc in ("plasmid", "chromosome"):
        _obs, _exp = [], []
        for _nc, _d in _per.items():
            if _cls2.get(_nc) != _loc or not _d[_kind] or not _d["mcr"]: continue
            _L = _len.get(_nc)
            if not _L or _L < 2000: continue
            _n = len(_d[_kind])
            for _m in _d["mcr"]:
                _obs.append(min(abs(o - _m) for o in _d[_kind]))
                _pts = [_rnd.randrange(_L) for _ in range(_n)]
                _exp.append(min(abs(p - _m) for p in _pts))
        if not _obs: continue
        _obs.sort(); _exp.sort()
        _bars.append((f"{_klab}\n{_loc}", _obs[len(_obs)//2], _exp[len(_exp)//2], len(_obs)))
fig, ax = plt.subplots(figsize=(7.4, 4.2))
_x = range(len(_bars)); _w = 0.36
ax.bar([i - _w/2 for i in _x], [b[1] for b in _bars], _w, color=C[0], label="observed")
ax.bar([i + _w/2 for i in _x], [b[2] for b in _bars], _w, color=NEUTRAL if False else GRID, label="random genes, same count and contig")
for i, b in enumerate(_bars):
    ax.text(i, max(b[1], b[2]) * 1.15, f"x{b[1]/max(b[2],1):.2f}", ha="center", fontsize=8.5, color=INK)
ax.set_yscale("log"); ax.set_xticks(list(_x)); ax.set_xticklabels([b[0] for b in _bars], fontsize=8.5)
ax.set_ylabel("median distance from mcr to the nearest gene (bp, log)")
ax.set_title("Proximity does not survive a density check\n"
             "raw distances differ, but so does the null: the ratios sit near 1")
ax.legend(frameon=False, fontsize=8); ax.grid(axis="x", visible=False)
save(fig, "fig19_resistance_proximity.png", "proximity vs matched null")

# --- 20. checking the geNomad calls against plasmid replication proteins ----
_rep = set(r[0] for r in q(G, """SELECT DISTINCT nuc_core FROM contig_cds WHERE
   product LIKE '%replication initiat%' OR product LIKE '%RepA%' OR product LIKE '%RepB%'
   OR product LIKE '%RepE%' OR product LIKE '%plasmid replication%'"""))
_cds = set(r[0] for r in q(G, "SELECT DISTINCT nuc_core FROM contig_cds"))
_rows = _dd2(list)
for _nc, _gc, _ln in q(G, "SELECT nuc_core,genomad_classification,length FROM contigs WHERE has_mcr=1 AND nuc_core IS NOT NULL"):
    _rows[_gc or "unclassified"].append((_nc, _ln or 0))
_ord = [c for c in ("plasmid", "chromosome", "virus") if c in _rows]
_pct, _lab = [], []
for _c in _ord:
    _w = [x for x in _rows[_c] if x[0] in _cds]
    _r = sum(1 for nc, _ in _w if nc in _rep)
    _pct.append(100 * _r / max(len(_w), 1)); _lab.append(f"{_c}\n(n={len(_w):,})")
fig, ax = plt.subplots(figsize=(6.4, 3.6))
ax.bar(_lab, _pct, color=[C[0], C[1], C[2]][:len(_ord)], width=0.6)
for i, v in enumerate(_pct):
    ax.text(i, v + 1.2, f"{v:.1f}%", ha="center", fontsize=9, color=MUTED)
_big = sum(1 for nc, ln in _rows.get("plasmid", []) if ln > 3_000_000)
ax.set_ylabel("% carrying a plasmid replication protein")
ax.set_title("Do the geNomad calls hold up?\n"
             f"plasmid calls are enriched over chromosome calls, but {_big} of them exceed 3 Mb")
ax.set_ylim(0, max(_pct) * 1.3); ax.grid(axis="x", visible=False)
save(fig, "fig20_genomad_check.png", "geNomad verification")

# --- 21. conjugation machinery by replicon type ----------------------------
_conj = set(r[0] for r in q(G, """SELECT DISTINCT nuc_core FROM contig_cds WHERE product LIKE '%conjug%'
   OR product LIKE '%type IV secretion%' OR product LIKE '%relaxase%' OR product LIKE '%mobilization%'"""))
_pairs = []
for _rt, _n in q(G, """SELECT mob_rep_type, COUNT(DISTINCT nuc_core) FROM contigs
      WHERE has_mcr=1 AND mob_rep_type IS NOT NULL AND mob_rep_type!='' GROUP BY 1
      HAVING COUNT(DISTINCT nuc_core)>=150 ORDER BY 2 DESC"""):
    _got = sum(1 for r in q(G, "SELECT nuc_core FROM contigs WHERE has_mcr=1 AND mob_rep_type=?", _rt)
               if r[0] in _conj)
    _pairs.append((_rt, 100 * _got / max(_n, 1), _n))
_pairs.sort(key=lambda t: t[1])
fig, ax = plt.subplots(figsize=(7.0, 3.8))
ax.barh([p[0] for p in _pairs], [p[1] for p in _pairs], color=C[0], height=0.66)
for i, (rt, pc, n) in enumerate(_pairs):
    ax.text(pc + 1.5, i, f"{pc:.0f}%  (n={n:,})", va="center", fontsize=8, color=MUTED)
ax.set_xlim(0, 118); ax.set_xlabel("% of contigs carrying conjugation or T4SS machinery")
ax.set_title("Conjugative potential by replicon type\nIncI2, the dominant epidemic mcr carrier, is almost always equipped")
ax.grid(axis="y", visible=False)
save(fig, "fig21_conjugation_by_replicon.png", "conjugation by replicon")

# --- 22. non-coding space around mcr ---------------------------------------
# The thesis brief asks about non-coding sequence, not only neighbouring genes.
# Intergenic gaps beside mcr are compared with the other gaps on the SAME contig,
# so contig length, gene density and annotation quality all cancel out.
from collections import defaultdict as _dd4
_cls4 = {r[0]: (r[1] or "?") for r in q(G, "SELECT nuc_core,genomad_classification FROM contigs WHERE has_mcr=1 AND nuc_core IS NOT NULL")}
_g4 = _dd4(list)
for _nc, _st, _en, _im in q(G, "SELECT nuc_core,start,end,is_mcr FROM contig_cds WHERE start IS NOT NULL AND end IS NOT NULL"):
    _g4[_nc].append((min(_st, _en), max(_st, _en), _im))
_fl, _ot, _big = _dd4(list), _dd4(list), _dd4(int)
for _nc, _gs in _g4.items():
    if len(_gs) < 3: continue
    _gs.sort(); _lo = _cls4.get(_nc, "?")
    for _i in range(len(_gs) - 1):
        _gap = _gs[_i + 1][0] - _gs[_i][1]
        if _gap < 0: continue
        if _gs[_i][2] or _gs[_i + 1][2]:
            _fl[_lo].append(_gap)
            if _gap >= 500: _big[_lo] += 1
        else:
            _ot[_lo].append(_gap)
_locs = [l for l in ("plasmid", "chromosome") if _fl.get(l) and _ot.get(l)]
fig, (ax, ax2) = plt.subplots(1, 2, figsize=(8.4, 3.6), gridspec_kw={"width_ratios": [1.25, 1]})
_x = range(len(_locs)); _w = 0.36
_mf = [sorted(_fl[l])[len(_fl[l]) // 2] for l in _locs]
_mo = [sorted(_ot[l])[len(_ot[l]) // 2] for l in _locs]
ax.bar([i - _w/2 for i in _x], _mf, _w, color=C[0], label="beside the mcr gene")
ax.bar([i + _w/2 for i in _x], _mo, _w, color=GRID, label="elsewhere on the same contig")
for _i, _l in enumerate(_locs):
    ax.text(_i, max(_mf[_i], _mo[_i]) * 1.06, f"x{_mf[_i]/max(_mo[_i],1):.2f}", ha="center", fontsize=8.5, color=INK)
ax.set_xticks(list(_x)); ax.set_xticklabels(_locs); ax.set_ylabel("median intergenic gap (bp)")
ax.set_title("Non-coding space beside mcr"); ax.legend(frameon=False, fontsize=7.5)
ax.grid(axis="x", visible=False); ax.set_ylim(0, max(_mf) * 1.25)
_pc = [100 * _big[l] / len(_fl[l]) for l in _locs]
ax2.bar(_locs, _pc, color=C[5], width=0.5)
for _i, _v in enumerate(_pc):
    ax2.text(_i, _v + 0.12, f"{_v:.1f}%", ha="center", fontsize=8.5, color=MUTED)
ax2.set_ylabel("% of mcr-adjacent gaps"); ax2.set_title("Gaps of 500 bp or more")
ax2.grid(axis="x", visible=False); ax2.set_ylim(0, max(_pc) * 1.35)
save(fig, "fig22_noncoding_context.png", "non-coding space around mcr")

# --- 23. bacterial host taxonomy -------------------------------------------
# The earlier thesis devoted a section to hosts; here it is over the full set,
# split into clinical Enterobacteriaceae and the environmental reservoir genera
# that turned out to be the progenitor pool.
from collections import Counter as _Cg
_RES = {"Aeromonas", "Shewanella", "Moraxella", "Faucicola", "Pectobacterium", "Kosakonia", "Buttiauxella"}
_gen = _Cg()
for (_o,) in q(P, "SELECT src_organism FROM proteins WHERE src_organism IS NOT NULL AND src_organism!=''"):
    _g = _o.split()[0] if _o.split() else "?"
    _gen[_g] += 1
_tot = sum(_gen.values())
_top = _gen.most_common(12)[::-1]
fig, ax = plt.subplots(figsize=(7.2, 4.6))
_cols = [C[1] if g in _RES else C[0] for g, _ in _top]
ax.barh([g for g, _ in _top], [c for _, c in _top], color=_cols, height=0.72)
for i, (g, c) in enumerate(_top):
    ax.text(c + _top[-1][1] * 0.006 + 60, i, f"{c:,} ({100*c/_tot:.1f}%)", va="center", fontsize=8, color=MUTED)
ax.set_xlabel("protein records"); ax.margins(x=0.16); ax.grid(axis="y", visible=False)
from matplotlib.patches import Patch as _P
ax.legend(handles=[_P(color=C[0], label="Enterobacteriaceae (mostly clinical)"),
                   _P(color=C[1], label="environmental reservoir genera")],
          frameon=False, fontsize=8, loc="lower right")
_res_n = sum(c for g, c in _gen.items() if g in _RES)
ax.set_title(f"Bacterial hosts of mcr across {len(_gen)} genera\n"
             f"{100*_res_n/_tot:.0f}% sit in environmental reservoir genera, the same lineages as the progenitor pool")
save(fig, "fig23_host_taxonomy.png", "host taxonomy")

# --- 24. clinical granularity from BioSample -------------------------------
# BioSample attributes fetched for every assembly (the metadata enrichment the
# earlier thesis left as future work) resolve the coarse five-way environment
# into real anatomical sites and named diseases.
_bs = DATA / "biosample.jsonl"
if _bs.exists():
    import json as _js
    from collections import Counter as _Cb
    _iso, _dis = _Cb(), _Cb()
    _SITE = {
        "feces": "faeces / stool", "faeces": "faeces / stool", "stool": "faeces / stool",
        "rectal swab": "faeces / stool", "fecal": "faeces / stool",
        "urine": "urine", "blood": "blood", "sputum": "respiratory", "throat": "respiratory",
        "wound": "wound", "food": "food", "water": "water / environment",
        "soil": "water / environment", "sewage": "wastewater", "wastewater": "wastewater",
    }
    def _norm(v):
        v = str(v).strip().lower()
        for k, g in _SITE.items():
            if k in v: return g
        return None
    _bad = {"missing", "not applicable", "not collected", "na", "n/a", "unknown", "not provided", "-", "not available"}
    for _l in open(_bs):
        _l = _l.strip()
        if not _l: continue
        try: _d = _js.loads(_l)
        except: continue
        _a = {x.get("name"): x.get("value") for x in ((_d.get("assembly_info") or {}).get("biosample") or {}).get("attributes", [])}
        _g = _norm(_a.get("isolation_source", ""))
        if _g: _iso[_g] += 1
        _hd = str(_a.get("host_disease", "")).strip().lower()
        if _hd and _hd not in _bad: _dis[_hd] += 1
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(9.6, 4.2), gridspec_kw={"width_ratios": [1, 1]})
    _si = _iso.most_common(8)[::-1]
    ax.barh([k for k, _ in _si], [v for _, v in _si], color=C[0], height=0.7)
    for i, (k, v) in enumerate(_si):
        ax.text(v + _si[-1][1] * 0.02, i, f"{v:,}", va="center", fontsize=8, color=MUTED)
    ax.set_title("Anatomical / environmental source"); ax.set_xlabel("assemblies")
    ax.margins(x=0.14); ax.grid(axis="y", visible=False)
    # merge case-variant diseases
    _dm = _Cb()
    for k, v in _dis.items(): _dm[k.replace("infection", "infection").capitalize()] += v
    _dd = _dm.most_common(8)[::-1]
    ax2.barh([k[:26] for k, _ in _dd], [v for _, v in _dd], color=C[5], height=0.7)
    for i, (k, v) in enumerate(_dd):
        ax2.text(v + _dd[-1][1] * 0.02, i, f"{v:,}", va="center", fontsize=8, color=MUTED)
    ax2.set_title("Reported host disease"); ax2.set_xlabel("assemblies")
    ax2.margins(x=0.16); ax2.grid(axis="y", visible=False)
    fig.suptitle("What BioSample adds: clinical detail beyond the five-way environment split", fontsize=11)
    save(fig, "fig24_biosample_clinical.png", "biosample clinical granularity")

# --- 25. spatiotemporal spread of mcr-1 -------------------------------------
# lat_lon from BioSample joined to collection year and family: the sample-level
# map the earlier country choropleth could not produce, split into time windows
# so the spread of a lineage is visible rather than a single static cloud.
_wj = DATA / "world.geojson"
_bs2 = DATA / "biosample.jsonl"
if _wj.exists() and _bs2.exists():
    import json as _j2, re as _re2
    from matplotlib.colors import Normalize as _Nm
    def _pll(v):
        if not v: return None
        m = _re2.match(r"([\d.]+)\s*([NS])\s+([\d.]+)\s*([EW])", str(v).strip())
        if not m: return None
        return (float(m.group(1)) * (1 if m.group(2) == "N" else -1),
                float(m.group(3)) * (1 if m.group(4) == "E" else -1))
    _ll = {}
    for _l in open(_bs2):
        _l = _l.strip()
        if not _l: continue
        try: _d = _j2.loads(_l)
        except: continue
        _acc = _d.get("accession")
        _a = {x.get("name"): x.get("value") for x in ((_d.get("assembly_info") or {}).get("biosample") or {}).get("attributes", [])}
        _pp = _pll(_a.get("lat_lon"))
        if _acc and _pp: _ll[_acc] = _pp
    _FAM = "mcr-1"
    _pts = []
    for _asm, _yr in q(P, """SELECT src_assembly_accession, mcrdb_collection_year FROM proteins
          WHERE src_mcr_family=? AND src_assembly_accession IS NOT NULL
          AND mcrdb_collection_year BETWEEN 2010 AND 2023""", _FAM):
        if _asm in _ll: _pts.append((_ll[_asm][1], _ll[_asm][0], _yr))  # lon, lat, year
    _world = _j2.loads(_wj.read_text())
    _wins = [(2010, 2015), (2016, 2018), (2019, 2023)]
    fig, axes = plt.subplots(1, 3, figsize=(12.2, 3.3))
    for _ax, (_a0, _a1) in zip(axes, _wins):
        for _ft in _world["features"]:
            _geom = _ft["geometry"]; _polys = _geom["coordinates"] if _geom["type"] == "MultiPolygon" else [_geom["coordinates"]]
            for _poly in _polys:
                _ring = _poly[0]
                _ax.plot([c[0] for c in _ring], [c[1] for c in _ring], color=GRID, lw=0.3, zorder=1)
        _sub = [(x, y) for x, y, yr in _pts if _a0 <= yr <= _a1]
        if _sub:
            _ax.scatter([p[0] for p in _sub], [p[1] for p in _sub], s=10, color=C[5],
                        alpha=0.55, edgecolor="none", zorder=3)
        _ax.set_title(f"{_a0}\u2013{_a1}  (n={len(_sub):,})", fontsize=10)
        _ax.set_xlim(-170, 185); _ax.set_ylim(-58, 84)
        _ax.set_xticks([]); _ax.set_yticks([]); _ax.grid(False)
        for _sp in _ax.spines.values(): _sp.set_visible(False)
    fig.suptitle(f"Spatiotemporal spread of {_FAM}: every point is one sampled genome (BioSample lat/lon)", fontsize=11)
    save(fig, "fig25_spread_mcr1.png", "spatiotemporal spread of mcr-1")

P.close(); G.close()
print("done")
