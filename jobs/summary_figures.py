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
labels = ["≥95% id & ≥95% cov", "≥95% cov, 75–95% id", "below"]
vals = [hi95, mid, low]
ax.barh(labels[::-1], vals[::-1], color=[C[5], C[3], C[1]][::-1], height=0.6)
for i, v in enumerate(vals[::-1]):
    ax.text(v + max(vals) * 0.01, i, f"{v:,}", va="center", fontsize=8, color=MUTED)
ax.set_xlabel("AMRFinderPlus gene hits"); ax.set_title("Quality of the ARG calls on mcr assemblies")
ax.grid(axis="y", visible=False); ax.margins(x=0.15)
save(fig, "fig09_arg_quality.png", "ARG call quality")

P.close(); G.close()
print("done")
