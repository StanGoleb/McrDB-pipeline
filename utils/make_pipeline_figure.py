#!/usr/bin/env python3
"""The pipeline as a directed graph, laid out by Graphviz.

Nodes are stages, edges are the data that passes between them. Phases become
clusters, so the shape of the pipeline reads off the picture rather than having
to be reconstructed from a stage table. Layout is Graphviz's, not hand-placed.

    python make_pipeline_figure.py <outdir>

Writes fig27_pipeline.png and fig27_pipeline.svg.
"""
import sys
import pydot

OUT = sys.argv[1] if len(sys.argv) > 1 else "."

FONT = "DejaVu Sans"
INK = "#222222"
EDGE = "#8a8a8a"

# One colour per phase, muted enough to keep the black stage labels readable.
PHASES = [
    ("collect",  "Collecting the records",      "#e8f0fa", "#2a78d6"),
    ("annot",    "Annotating the context",      "#eaf5ee", "#1a8f4c"),
    ("classify", "Classification and search",   "#f6eef6", "#8e5ea2"),
    ("db",       "Databases",                   "#fdf0e6", "#d9822b"),
    ("nbh",      "Gene neighbourhoods",         "#fdecf3", "#e0679a"),
    ("other",    "Further analyses",            "#f0f0f0", "#666666"),
]

# stage id -> (phase, label, tool)
STAGES = {
    "01": ("collect",  "01 run_mmseqs",             "MMseqs2 search"),
    "02": ("collect",  "02 fetch_proteins",         "NCBI efetch"),
    "03": ("collect",  "03 fetch_ipg",              "IPG report"),
    "04": ("collect",  "04 dedup_ipg",              "coordinate dedup"),
    "05": ("collect",  "05 fetch_nuccore",          "NCBI nuccore"),
    "06": ("collect",  "06 parse_nuccore",          "GenBank to CDS"),
    "07": ("collect",  "07 extract_flanks",         "FLANK_BP, 10 kb"),
    "08": ("collect",  "08 nuccore_meta",           "contig length"),

    "09a": ("annot",   "09 genomad",                "plasmid/chrom/virus"),
    "09b": ("annot",   "09 mobsuite",               "replicon, relaxase, MPF"),
    "09c": ("annot",   "09 tncomp",                 "transposons, IS"),
    "10":  ("annot",   "10 extract/split proteins", "batches of 10 000"),
    "11a": ("annot",   "11 amrfinder",              "ARG"),
    "11b": ("annot",   "11 metgenedb",              "metal, by alignment"),
    "11c": ("annot",   "11 methmm",                 "metal, by HMM"),
    "11d": ("annot",   "11 eggnog",                 "function, COG"),
    "16":  ("annot",   "16 annotate_coex",          "same, on co-occurring"),

    "12": ("classify", "12 dedup_seqs",             "FASTA"),
    "13": ("classify", "13 AllVs116",               "vs 116 prototypes"),
    "14": ("classify", "14 closest_ref",            "family assignment"),

    "17a": ("db",      "17 protein_database",       ""),
    "17b": ("db",      "17 genome_database",        ""),
    "18b": ("db",      "18b refactor_proteins",     "sequence dedup, IDs"),
    "18":  ("db",      "18 build_sqlite",           "application databases"),
    "31":  ("db",      "31 contig_cds",             "CDS window, for drawing"),

    "23":  ("nbh",     "23 flankseq_cluster",       "orthologues at 50%"),
    "23b": ("nbh",     "23b group_neighborhoods",   "Jaccard at least 0.5"),
    "24":  ("nbh",     "24 clinker_groups",         "one figure per group"),

    "37":  ("nbh",     "37 cluster_levels",         "60/70/80/90%"),
    "33":  ("db",      "33 parse_eggnog",           "joinable function table"),

    "22": ("other",    "22 vcontact",               "viral clusters"),
    "26": ("collect",  "26 fetch_biosample",        "lat_lon, host_disease"),
    "27": ("other",    "27 islands_dimob",          "genomic islands"),
    "28": ("other",    "28 candidate_cds",          "candidate context"),
    "30": ("other",    "30 parse_gb",               "whole-contig CDS"),
    "25": (None,       "25 summary",                "numbers and figures"),
}

# (from, to, label)
EDGES = [
    # collection chain
    ("01", "02", "hits"),
    ("02", "03", "proteins"),
    ("03", "04", "IPG rows"),
    ("04", "05", "assemblies"),
    ("05", "06", "GenBank"),
    ("06", "07", "CDS"),
    ("06", "08", ""),
    ("06", "10", "proteins"),
    ("05", "09a", "contigs"),

    # annotation fan-out
    ("09a", "09b", ""),
    ("09b", "09c", ""),
    ("10", "11a", ""),
    ("10", "11b", ""),
    ("10", "11c", ""),
    ("10", "11d", ""),
    ("10", "16", ""),

    # classification
    ("04", "12", "records"),
    ("12", "13", ""),
    ("13", "14", "identity, coverage"),
    ("23", "37", "same proteins"),
    ("11d", "33", "3.2 GB"),

    # into the databases
    ("14", "17a", "classified"),
    ("17a", "18b", ""),
    ("26", "18b", "BioSample"),
    ("18b", "17b", "protein-genome link"),
    ("09c", "17b", "contig annotation"),
    ("11a", "17b", "gene annotation"),
    ("16", "17b", ""),
    ("17b", "18", ""),
    ("18b", "18", ""),
    ("31", "18", ""),
    ("07", "31", ""),

    # neighbourhoods
    ("07", "23", "CDS parquet"),
    ("23", "23b", "orthologue groups"),
    ("23b", "24", "representatives"),
    ("24", "18", "figures"),
    ("23b", "18", "groups, variants"),

    # further analyses
    ("05", "30", "gb tree"),
    ("30", "27", "whole-contig CDS"),
    ("30", "28", ""),
    ("09a", "22", "viral contigs"),
    ("09a", "27", "chromosomal contigs"),
    ("13", "18", "search index"),
    ("18", "25", ""),
]


def main():
    g = pydot.Dot("mcrdb", graph_type="digraph", rankdir="TB",
                  fontname=FONT, bgcolor="white", compound="true",
                  nodesep="0.28", ranksep="0.60", pad="0.3", newrank="true",
                  splines="spline", concentrate="true")
    g.set_node_defaults(shape="box", style="filled,rounded", fontname=FONT,
                        fontsize="11", color="#ffffff", fontcolor=INK,
                        margin="0.14,0.08", penwidth="1.2")
    g.set_edge_defaults(color=EDGE, fontname=FONT, fontsize="8.5",
                        fontcolor="#666666", arrowsize="0.7", penwidth="1.0")

    clusters = {}
    for key, title, fill, accent in PHASES:
        c = pydot.Cluster(key, label=f"  {title}  ", fontname=FONT, fontsize="13",
                          fontcolor=accent, style="filled,rounded",
                          fillcolor=fill, color=accent, penwidth="1.4",
                          labeljust="l", margin="12")
        clusters[key] = (c, accent)
        g.add_subgraph(c)

    for sid, (phase, label, tool) in STAGES.items():
        text = f"{label}\\n{tool}" if tool else label
        if phase is None:                      # terminal node, outside every phase box
            g.add_node(pydot.Node(sid, label=text, fillcolor="white", color="#999999"))
            continue
        c, accent = clusters[phase]
        c.add_node(pydot.Node(sid, label=text, fillcolor="white", color=accent))

    for a, b, lab in EDGES:
        g.add_edge(pydot.Edge(a, b, label=f" {lab} " if lab else ""))

    for ext in ("png", "svg"):
        path = f"{OUT}/fig27_pipeline.{ext}"
        g.write(path, format=ext)
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
