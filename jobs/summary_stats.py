#!/usr/bin/env python3
"""Compute every headline number for the MCRDB summary from the built databases.

Writes a single JSON so the summary document and the figures are generated from
one source of truth rather than hand-copied numbers.

Usage:  python3 summary_stats.py [DATA_DIR] [OUT_JSON]
DATA_DIR defaults to $MCRDB_DATA_DIR, then to /home/lambi/mcrdb/data.
"""
import json, os, sqlite3, sys
from pathlib import Path

DATA = Path(sys.argv[1] if len(sys.argv) > 1 else os.environ.get("MCRDB_DATA_DIR", "/home/lambi/mcrdb/data"))
OUT = Path(sys.argv[2] if len(sys.argv) > 2 else DATA / "summary_stats.json")

P = sqlite3.connect(f"file:{DATA/'proteins.sqlite'}?mode=ro", uri=True)
G = sqlite3.connect(f"file:{DATA/'genomes.sqlite'}?mode=ro", uri=True)
M = sqlite3.connect(f"file:{DATA/'mmseqs_index.sqlite'}?mode=ro", uri=True)

def one(con, q, *a):
    r = con.execute(q, a).fetchone()
    return r[0] if r else None

def rows(con, q, *a):
    return con.execute(q, a).fetchall()

def has_table(con, name):
    return one(con, "SELECT COUNT(*) FROM sqlite_master WHERE type='table' AND name=?", name) > 0

s = {}

# ---------- protein records ----------
s["proteins"] = {
    "records": one(P, "SELECT COUNT(*) FROM proteins"),
    "with_sequence": one(P, "SELECT COUNT(*) FROM proteins WHERE src_protein_sequence IS NOT NULL AND src_protein_sequence!=''"),
    "distinct_assemblies": one(P, "SELECT COUNT(DISTINCT src_assembly_accession) FROM proteins WHERE src_assembly_accession IS NOT NULL AND src_assembly_accession!=''"),
    "without_assembly": one(P, "SELECT COUNT(*) FROM proteins WHERE src_assembly_accession IS NULL OR src_assembly_accession=''"),
    "distinct_organisms": one(P, "SELECT COUNT(DISTINCT src_organism) FROM proteins WHERE src_organism IS NOT NULL AND src_organism!=''"),
    "distinct_countries": one(P, "SELECT COUNT(DISTINCT src_country) FROM proteins WHERE src_country IS NOT NULL AND src_country!=''"),
    "annotated_family": one(P, "SELECT COUNT(*) FROM proteins WHERE src_mcr_family IS NOT NULL AND src_mcr_family NOT IN ('','missing')"),
    "family_counts": dict(rows(P, "SELECT COALESCE(NULLIF(src_mcr_family,''),'unassigned') f, COUNT(*) FROM proteins GROUP BY f ORDER BY COUNT(*) DESC")),
    "distinct_subfamilies": one(P, "SELECT COUNT(DISTINCT src_mcr_subfamily) FROM proteins WHERE src_mcr_subfamily IS NOT NULL AND src_mcr_subfamily NOT IN ('','missing')"),
    "year_counts": dict(rows(P, "SELECT mcrdb_collection_year, COUNT(*) FROM proteins WHERE mcrdb_collection_year IS NOT NULL AND mcrdb_collection_year BETWEEN 1980 AND 2030 GROUP BY 1 ORDER BY 1")),
    "top_countries": dict(rows(P, "SELECT src_country, COUNT(*) FROM proteins WHERE src_country IS NOT NULL AND src_country!='' GROUP BY 1 ORDER BY 2 DESC LIMIT 15")),
    "top_hosts": dict(rows(P, "SELECT mcrdb_host_group, COUNT(*) FROM proteins WHERE mcrdb_host_group IS NOT NULL AND mcrdb_host_group!='' GROUP BY 1 ORDER BY 2 DESC LIMIT 12")),
    "environments": dict(rows(P, "SELECT mcrdb_environment, COUNT(*) FROM proteins WHERE mcrdb_environment IS NOT NULL AND mcrdb_environment!='' GROUP BY 1 ORDER BY 2 DESC LIMIT 12")),
    "with_context_columns": one(P, "SELECT COUNT(*) FROM proteins WHERE mcrdb_other_arg_contig IS NOT NULL") if True else None,
}

# ---------- genomes ----------
s["genomes"] = {
    "assemblies": one(G, "SELECT COUNT(*) FROM assemblies"),
    "contigs_total": one(G, "SELECT COUNT(*) FROM contigs"),
    "contigs_mcr": one(G, "SELECT COUNT(*) FROM contigs WHERE contig_class='mcr_contig'"),
    "contigs_coex": one(G, "SELECT COUNT(*) FROM contigs WHERE contig_class='coex_contig'"),
    "gene_hits": one(G, "SELECT COUNT(*) FROM hits"),
    "is_mcr": one(G, "SELECT SUM(is_mcr) FROM hits"),
    "is_arg": one(G, "SELECT SUM(is_arg) FROM hits"),
    "is_mrg": one(G, "SELECT SUM(is_mrg) FROM hits"),
    "mcr_family_hits": dict(rows(G, "SELECT COALESCE(NULLIF(mcr_family,''),'unassigned'), COUNT(*) FROM hits WHERE is_mcr=1 GROUP BY 1 ORDER BY 2 DESC")),
    "genomad_mcr_contigs": dict(rows(G, "SELECT COALESCE(genomad_classification,'unclassified'), COUNT(*) FROM contigs WHERE has_mcr=1 GROUP BY 1 ORDER BY 2 DESC")),
    "arg_quality": {
        "tier_95_95": one(G, "SELECT COUNT(*) FROM hits WHERE is_arg=1 AND amr_pident>=95 AND amr_qcov>=95"),
        "tier_95_75": one(G, "SELECT COUNT(*) FROM hits WHERE is_arg=1 AND amr_qcov>=95 AND amr_pident>=75"),
        "below": one(G, "SELECT COUNT(*) FROM hits WHERE is_arg=1 AND (amr_qcov<95 OR amr_pident<75)"),
    },
    "contig_length": {
        "min": one(G, "SELECT MIN(length) FROM contigs WHERE length>0"),
        "max": one(G, "SELECT MAX(length) FROM contigs WHERE length>0"),
        "median_mcr": one(G, "SELECT length FROM contigs WHERE has_mcr=1 AND length>0 ORDER BY length LIMIT 1 OFFSET (SELECT COUNT(*)/2 FROM contigs WHERE has_mcr=1 AND length>0)"),
    },
}

# ---------- MMseqs reference search ----------
s["mmseqs"] = {
    "hit_rows": one(M, "SELECT COUNT(*) FROM mmseqs_hits"),
    "reference_targets": one(M, "SELECT COUNT(DISTINCT substr(target,1,instr(target||'|','|')-1)) FROM mmseqs_hits"),
    "query_sequences": one(M, "SELECT COUNT(DISTINCT substr(query,1,instr(query||'|','|')-1)) FROM mmseqs_hits"),
}

# ---------- gene neighbourhoods ----------
nb = {}
if has_table(G, "neighborhood_types"):
    nb["exact_types"] = one(G, "SELECT COUNT(*) FROM neighborhood_types")
    nb["exact_types_recurring"] = one(G, "SELECT COUNT(*) FROM neighborhood_types WHERE size>=2")
if has_table(G, "contig_group"):
    nb["contigs_grouped"] = one(G, "SELECT COUNT(*) FROM contig_group")
    nb["similarity_groups"] = one(G, "SELECT COUNT(DISTINCT group_id) FROM contig_group")
if has_table(G, "contig_variant"):
    nb["variants"] = one(G, "SELECT COUNT(DISTINCT group_id||':'||variant_idx) FROM contig_variant")
    nb["group_sizes"] = [r[0] for r in rows(G, "SELECT COUNT(*) c FROM contig_variant GROUP BY group_id ORDER BY c DESC")]
if has_table(G, "contig_cds"):
    nb["context_genes"] = one(G, "SELECT COUNT(*) FROM contig_cds")
    nb["contigs_with_context"] = one(G, "SELECT COUNT(DISTINCT nuc_core) FROM contig_cds")
s["neighbourhoods"] = nb

# ---------- reference identity matrix ----------
mx = DATA.parent / "app" / "lib" / "data" / "homologyMatrix.json"
if not mx.exists():
    mx = Path("/home/lambi/mcrdb/app/lib/data/homologyMatrix.json")
if mx.exists():
    hm = json.loads(mx.read_text())
    s["identity_matrix"] = {"families": len(hm["families"]), "subfamilies": len(hm["subfamilies"])}

for c in (P, G, M):
    c.close()

OUT.write_text(json.dumps(s, indent=2, ensure_ascii=False))
print(f"wrote {OUT}")
for k, v in s.items():
    print(f"\n[{k}]")
    for kk, vv in (v.items() if isinstance(v, dict) else []):
        if isinstance(vv, dict):
            head = list(vv.items())[:6]
            print(f"  {kk}: " + ", ".join(f"{a}={b}" for a, b in head) + (" ..." if len(vv) > 6 else ""))
        elif isinstance(vv, list):
            print(f"  {kk}: {vv[:8]}{' ...' if len(vv) > 8 else ''}")
        else:
            print(f"  {kk}: {vv}")
