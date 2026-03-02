#!/usr/bin/env python3
"""
Interactive upset-like dot-plot (plotly) for assembly -> closest_family multiplicities.

- Fixes signature construction logic (uses exact multiset of family:count per assembly).
- Orders family names naturally so mcr-10 follows mcr-9.
- Colors dots by multiplicity (capped), uniform size.
- Connects dots vertically within each signature column.
- Shows all signatures (no TOP limit).
- Writes summary CSV to data/nuccore/meta/assembly_family_signatures_v2.csv
- Writes interactive HTML to data/nuccore/meta/assembly_family_intersections_plotly_v2.html

Usage:
    python3 jobs/multicds_upset_plot.py
"""
from pathlib import Path
import sys
import re
import pandas as pd
import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots

# CONFIG
INPUT_CSV = Path("data/ipg/meta/ipg_dedup_v5_w_meta2_mmseq_query.csv")
OUTDIR = Path("data/nuccore/meta")
OUT_HTML = OUTDIR / "assembly_family_intersections_plotly_v2.html"
OUT_TABLE = OUTDIR / "assembly_family_signatures_v2.csv"

MAX_MULT = 6           # cap multiplicity for color

if not INPUT_CSV.exists():
    print(f"Missing input CSV: {INPUT_CSV}", file=sys.stderr)
    sys.exit(1)
OUTDIR.mkdir(parents=True, exist_ok=True)

# helpers
def norm_val(x):
    s = str(x).strip()
    if s.upper() in ("", "NA", "N/A", "NONE", "NULL"):
        return ""
    return s

def natural_key_family(name):
    """
    Natural sort key: if name contains pattern like mcr-10, extract prefix and number.
    Handles formats like: mcr-1, mcr-10, mcr-9.1, etc.
    """
    if not name:
        return ("", 0, "")
    # Match pattern: letters/chars, then dash/hyphen, then number
    m = re.search(r'^([a-zA-Z]+)[-_](\d+)(.*)$', name)
    if m:
        prefix = m.group(1).lower()
        num = int(m.group(2))
        suffix = m.group(3).lower()
        return (prefix, num, suffix)
    return (name.lower(), 0, "")

def signature_key_from_dict(famd):
    """
    Given dict family->count produce a canonical tuple key:
    sorted by family name; include only non-empty family names and positive counts.
    Returns a tuple of ( (fam, count), ... )
    """
    items = tuple(sorted(((fam, int(cnt)) for fam, cnt in famd.items() if fam and int(cnt) > 0), key=lambda x: x[0]))
    return items

# load
df = pd.read_csv(INPUT_CSV, dtype=str, keep_default_na=False)

for col in ("assembly", "closest_family"):
    if col not in df.columns:
        print(f"Missing required column: {col}", file=sys.stderr)
        sys.exit(1)

df["assembly_n"] = df["assembly"].map(norm_val)
df["family_n"] = df["closest_family"].map(norm_val)

# Filter out rows with empty assembly or family
df = df[(df["assembly_n"] != "") & (df["family_n"] != "")].copy()

# Consider assemblies with >= 3 CDS (rows)
asm_counts = df.groupby("assembly_n").size().rename("cds_count")
asm_ge3 = asm_counts[asm_counts >= 3].index.tolist()
df_sel = df[df["assembly_n"].isin(asm_ge3)].copy()

# Compute family counts per assembly
fam_counts = df_sel.groupby(["assembly_n", "family_n"]).size().rename("count").reset_index()

# Build assembly -> {family:count}
assembly_to_family = {}
for asm, g in fam_counts.groupby("assembly_n"):
    d = {row["family_n"]: int(row["count"]) for _, row in g.iterrows() if row["family_n"]}
    if d:  # only add if non-empty
        assembly_to_family[asm] = d

# Build signature (canonical multiset) and summary rows
rows = []
for asm, famd in assembly_to_family.items():
    sig_key = signature_key_from_dict(famd)  # tuple
    if not sig_key:
        continue
    # turn into compact string for CSV but keep key for grouping
    sig_str = "|".join(f"{fam}:{cnt}" for fam, cnt in sig_key)
    rows.append({"assembly": asm, "signature_key": sig_key, "signature": sig_str, "total_cds": sum(famd.values()), "families": famd})

sig_df = pd.DataFrame(rows)
if sig_df.empty:
    print("No assemblies with >=3 CDS found. Exiting.", file=sys.stderr)
    sys.exit(0)

# Frequency of each signature (group identical multisets)
sig_counts = sig_df.groupby("signature", as_index=False).agg(num_assemblies=("assembly","count"))

# Merge back to sig_df
sig_df = sig_df.merge(sig_counts, on="signature", how="left")

# Build unique signature summary and save
sig_summary = (
    sig_df[["signature", "num_assemblies", "total_cds", "families"]]
    .drop_duplicates(subset=["signature"])
    .sort_values(["num_assemblies", "signature"], ascending=[False, True])
    .reset_index(drop=True)
)

# make families_summary string for CSV
sig_summary["families_summary"] = sig_summary["families"].map(lambda d: ";".join(f"{k}:{v}" for k, v in sorted(d.items(), key=lambda x: natural_key_family(x[0]))))
sig_summary[["signature", "num_assemblies", "total_cds", "families_summary"]].to_csv(OUT_TABLE, index=False)
print(f"Wrote signature summary CSV to: {OUT_TABLE}")

# Use ALL signatures (no TOP limit)
top_sigs = sig_summary.copy()
if top_sigs.empty:
    print("No signatures to plot. Exiting.", file=sys.stderr)
    sys.exit(0)

# Collect families across all signatures and natural-sort them
families = sorted({fam for fams in top_sigs["families"] for fam in fams.keys() if fam}, key=natural_key_family)

print(f"Families sorted (top to bottom): {families}")

# Build matrix: for each signature, get one families dict
sig_order = top_sigs["signature"].tolist()
sig_fams = {sig: top_sigs.loc[top_sigs["signature"]==sig, "families"].iloc[0] for sig in sig_order}

# Prepare scatter points and connection lines
x = []
y = []
colors = []
texts = []

# For connections: collect y-positions per signature column
sig_column_families = {}  # sig_idx -> list of family indices

for j, sig in enumerate(sig_order):
    famd = sig_fams.get(sig, {}) or {}
    fam_indices = []
    for i, fam in enumerate(families):
        cnt = int(famd.get(fam, 0))
        if cnt <= 0:
            continue
        cnt_clipped = min(cnt, MAX_MULT)
        x.append(j)
        y.append(i)
        fam_indices.append(i)
        colors.append(cnt_clipped)
        texts.append(f"family: {fam}<br>count: {cnt}")
    sig_column_families[j] = fam_indices

# Build plotly figure: bar + scatter (dot-matrix)
x_labels = [str(idx+1) for idx in range(len(sig_order))]
bar_vals = top_sigs["num_assemblies"].values

fig = make_subplots(rows=2, cols=1, shared_xaxes=True,
                    row_heights=[0.2, 0.8], vertical_spacing=0.01,
                    specs=[[{"type":"bar"}],[{"type":"scatter"}]])

# Top bar
fig.add_trace(go.Bar(
    x=x_labels, 
    y=bar_vals, 
    marker_color="steelblue", 
    showlegend=False,
    text=bar_vals,
    textposition='outside',
    textfont=dict(size=10)
), row=1, col=1)

# Add vertical connecting lines between dots in each signature column
for j, fam_indices in sig_column_families.items():
    if len(fam_indices) > 1:
        # Sort indices to draw line from top to bottom
        sorted_indices = sorted(fam_indices)
        line_x = [x_labels[j]] * len(sorted_indices)
        line_y = [families[idx] for idx in sorted_indices]
        
        fig.add_trace(go.Scatter(
            x=line_x,
            y=line_y,
            mode='lines',
            line=dict(color='darkgray', width=2),
            showlegend=False,
            hoverinfo='skip'
        ), row=2, col=1)

# Scatter as dot-matrix (families on y, signatures on x)
scatter_x = [x_labels[v] for v in x]
scatter_y = [families[v] for v in y]

# Discrete color map
discrete_colors = {
    1: "rgb(254,224,210)",
    2: "rgb(252,187,161)",
    3: "rgb(252,146,114)",
    4: "rgb(251,106,74)",
    5: "rgb(222,45,38)",
    6: "rgb(165,15,21)",
}

marker_colors = [discrete_colors[c] for c in colors]

# scatter trace - larger uniform size
fig.add_trace(go.Scatter(
    x=scatter_x,
    y=scatter_y,
    mode="markers",
    marker=dict(
        size=18,  # larger size
        color=marker_colors,
        line=dict(width=1, color='white')
    ),
    text=texts,
    hoverinfo="text",
    showlegend=False
), row=2, col=1)

# Add discrete legend manually
for mult in range(1, MAX_MULT + 1):
    label = str(mult) if mult < MAX_MULT else f"{mult}+"
    fig.add_trace(go.Scatter(
        x=[None], y=[None],
        mode='markers',
        marker=dict(size=18, color=discrete_colors[mult], line=dict(width=1, color='white')),
        name=label,
        showlegend=True
    ))

# layout tweaks - ensure categorical y-axis with proper ordering
fig.update_yaxes(
    categoryorder='array',
    categoryarray=families,  # explicit order from top to bottom
    row=2, 
    col=1, 
    title_text="Family", 
    showgrid=False
)
fig.update_yaxes(title_text="# Assemblies", row=1, col=1, showgrid=False)
fig.update_xaxes(showgrid=False, row=2, col=1, title_text="")
fig.update_xaxes(showgrid=False, showticklabels=False, row=1, col=1)
fig.update_xaxes(tickmode="array", tickvals=x_labels, row=2, col=1, showticklabels=False)

fig.update_layout(
    height=max(700, 200 + len(families) * 20),
    width=max(1200, 300 + len(x_labels) * 8),
    title=dict(
        text="MultiCDS assemblies MCR families plot",
        font=dict(size=16)
    ),
    showlegend=True,
    legend=dict(
        title=dict(text="Copies"),
        orientation="v",
        x=1.01,
        y=0.5,
        xanchor="left",
        yanchor="middle"
    ),
    margin=dict(l=150, r=120, t=80, b=80),
    plot_bgcolor="white",
    paper_bgcolor="white"
)

# Save interactive HTML
fig.write_html(OUT_HTML, include_plotlyjs="cdn")
print(f"Wrote interactive plot to: {OUT_HTML}")

# Save cleaned signature frequency table (all signatures)
top_table = top_sigs[["signature", "num_assemblies", "total_cds", "families_summary"]].copy()
top_table.insert(0, "rank", range(1, len(top_table) + 1))
top_table.to_csv(OUTDIR / "assembly_signature_frequencies_top_v2.csv", index=False)
print(f"Wrote signature frequency table to: {OUTDIR / 'assembly_signature_frequencies_top_v2.csv'}")

# Brief stdout summary
print()
print(f"Assemblies with >=3 CDS considered: {len(assembly_to_family)}")
print(f"Unique signatures found: {sig_summary.shape[0]}")
print(f"All {len(x_labels)} signatures plotted.")
