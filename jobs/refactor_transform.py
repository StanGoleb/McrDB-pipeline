#!/usr/bin/env python3
"""MCRDB data-model refactor transform (portable core, used by the pipeline).

Pipeline: dedup -> normalize (host, date) -> mint stable mcrdb_id -> prefix columns.
Operates on a pandas DataFrame with the *current* proteins column names; can also
be run standalone against proteins.sqlite for validation.

See REFACTOR_PLAN.md for the agreed decisions.
"""
import argparse
import hashlib
import json
import sqlite3
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from normalize_dates import normalize_collection_date  # noqa: E402


# --------------------------------------------------------------------------
# dedup helpers
# --------------------------------------------------------------------------
def nuc_core(acc):
    """Nucleotide accession -> bare core: strip RefSeq prefix (NZ_/NC_/NG_) and version."""
    if not isinstance(acc, str) or not acc:
        return None
    s = acc
    for p in ("NZ_", "NC_", "NG_"):
        if s.startswith(p):
            s = s[len(p):]
            break
    if "." in s:
        s = s.rsplit(".", 1)[0]
    return s


def source_db(nuc_acc):
    n = nuc_acc or ""
    if n.startswith("NG_"):
        return "RefSeqGene"
    if n.startswith(("NZ_", "NC_")):
        return "RefSeq"
    return "INSDC"


def source_tier(protein_acc, nuc_acc):
    """Lower = preferred as the surviving canonical row. RefSeq genomic > INSDC > RefSeqGene."""
    n = nuc_acc or ""
    if n.startswith(("NZ_", "NC_")):
        base = 0          # RefSeq genomic (real isolate, links to genomes)
    elif n.startswith("NG_"):
        base = 2          # RefSeqGene (reference gene, not an isolate)
    else:
        base = 1          # INSDC / GenBank
    is_wp = isinstance(protein_acc, str) and protein_acc.startswith("WP_")
    return (base, 0 if is_wp else 1)


def _seq_hash(seq):
    if not isinstance(seq, str) or not seq:
        return None
    return hashlib.sha1(seq.encode()).hexdigest()[:16]


def dedup_proteins(records):
    """Collapse rows that represent the same physical locus.

    Identity (same physical record): identical protein_sequence + same nucleotide
    core (NZ_X == X). Canonical = RefSeq-preferred (source_tier). All source
    protein/nucleotide accessions are retained as cross-refs. A second pass folds
    redundant RefSeqGene (NG_) rows into a matching isolate row (same sequence +
    same non-empty strain). Same sequence + different isolate stays separate.
    """
    # ---- pass 1: group by (sequence, nuc_core) ----
    groups = {}
    order = []
    for i, r in enumerate(records):
        seq = r.get("protein_sequence")
        if seq:
            key = ("seq", _seq_hash(seq), nuc_core(r.get("nucleotide_accession")))
        else:
            key = ("uniq", i)  # no sequence -> cannot confirm identity, keep separate
        if key not in groups:
            groups[key] = []
            order.append(key)
        groups[key].append(r)

    survivors = []
    for key in order:
        members = sorted(
            groups[key],
            key=lambda r: source_tier(r.get("protein_accession"), r.get("nucleotide_accession")),
        )
        canon = dict(members[0])
        prot_accs, nuc_accs, dbs = [], [], []
        for m in members:
            if m.get("protein_accession"):
                prot_accs.append(m["protein_accession"])
            if m.get("nucleotide_accession"):
                nuc_accs.append(m["nucleotide_accession"])
            dbs.append(source_db(m.get("nucleotide_accession")))
        canon["_src_prot"] = prot_accs
        canon["_src_nuc"] = nuc_accs
        canon["_src_dbs"] = dbs
        canon["_n_merged"] = len(members)
        survivors.append(canon)

    # ---- pass 2: fold redundant RefSeqGene (NG_) survivors into isolate rows ----
    # index non-NG survivors by (seq_hash, strain)
    by_seq_strain = {}
    for r in survivors:
        if not str(r.get("nucleotide_accession") or "").startswith("NG_"):
            strain = (r.get("strain") or "").strip()
            if r.get("protein_sequence") and strain:
                by_seq_strain.setdefault((_seq_hash(r["protein_sequence"]), strain), r)

    final = []
    folded = 0
    for r in survivors:
        if str(r.get("nucleotide_accession") or "").startswith("NG_") and r.get("protein_sequence"):
            strain = (r.get("strain") or "").strip()
            host = by_seq_strain.get((_seq_hash(r["protein_sequence"]), strain)) if strain else None
            if host is not None:
                host["_src_prot"] += r["_src_prot"]
                host["_src_nuc"] += r["_src_nuc"]
                host["_src_dbs"] += r["_src_dbs"]
                host["_n_merged"] += r["_n_merged"]
                folded += 1
                continue
        final.append(r)

    # finalize cross-ref columns (sorted unique)
    for r in final:
        r["mcrdb_source_protein_accessions"] = json.dumps(sorted(set(r.pop("_src_prot"))))
        r["mcrdb_source_nucleotide_accessions"] = json.dumps(sorted(set(r.pop("_src_nuc"))))
        r["mcrdb_source_dbs"] = json.dumps(sorted(set(r.pop("_src_dbs"))))
        r.pop("_n_merged", None)
    return final, folded


# --------------------------------------------------------------------------
# normalization
# --------------------------------------------------------------------------
def load_host_map(path):
    m = {}
    df = pd.read_csv(path, dtype=str).fillna("")
    for _, row in df.iterrows():
        m[row["host_raw"]] = (row["host_group"], row["host_scientific"], row["host_common"])
    return m


def normalize_host(records, host_map):
    miss = set()
    for r in records:
        raw = (r.get("host") or "").strip()
        g, sci, com = host_map.get(raw, ("", "", ""))
        if raw and raw not in host_map:
            miss.add(raw)
        r["mcrdb_host_group"] = g or None
        r["mcrdb_host_scientific"] = sci or None
        r["mcrdb_host_common"] = com or None
    return miss


def normalize_dates(records):
    for r in records:
        iso, year, prec = normalize_collection_date(r.get("collection_date"))
        r["mcrdb_collection_date_iso"] = iso
        r["mcrdb_collection_year"] = year
        r["mcrdb_collection_date_precision"] = prec


# --------------------------------------------------------------------------
# stable serial id registry
# --------------------------------------------------------------------------
def identity_for_registry(r):
    seq = r.get("protein_sequence")
    anchor = _seq_hash(seq) if seq else ("acc:" + str(r.get("protein_accession")))
    return f"{nuc_core(r.get('nucleotide_accession'))}|{anchor}"


def mint_serial_ids(records, registry_path):
    reg = {}
    if registry_path and Path(registry_path).exists():
        for line in Path(registry_path).read_text().splitlines():
            if "\t" in line:
                ident, sid = line.split("\t", 1)
                reg[ident] = sid
    next_n = (max((int(v.split("-P")[1]) for v in reg.values()), default=0) + 1) if reg else 1
    # deterministic order for brand-new identities
    for r in sorted(records, key=identity_for_registry):
        ident = identity_for_registry(r)
        if ident not in reg:
            reg[ident] = f"MCRDB-P{next_n:06d}"
            next_n += 1
    for r in records:
        r["mcrdb_id"] = reg[identity_for_registry(r)]
    if registry_path:
        Path(registry_path).write_text(
            "".join(f"{k}\t{v}\n" for k, v in sorted(reg.items(), key=lambda kv: kv[1]))
        )
    return reg


# --------------------------------------------------------------------------
# column prefixing
# --------------------------------------------------------------------------
RENAME = {
    "protein_id": "mcrdb_uuid",
    "protein_accession": "src_protein_accession",
    "nucleotide_accession": "src_nucleotide_accession",
    "assembly_accession": "src_assembly_accession",
    "product_name": "src_product_name",
    "organism": "src_organism",
    "strain": "src_strain",
    "geo_loc_name": "src_geo_loc_name",
    "country": "src_country",
    "lat_lon": "src_lat_lon",
    "collection_date": "src_collection_date",
    "isolation_source": "src_isolation_source",
    "host": "src_host",
    "plasmid": "src_plasmid",
    "note": "src_note",
    "db_xref": "src_db_xref",
    "submitter_seqid": "src_submitter_seqid",
    "mol_type": "src_mol_type",
    "protein_sequence": "src_protein_sequence",
    "query_accession": "mcrdb_query_accession",
    "query_sequence": "mcrdb_query_sequence",
    "mcr_family": "mcrdb_mcr_family",
    "mcr_subfamily": "mcrdb_mcr_subfamily",
    "closest_family": "mcrdb_closest_family",
    "closest_subfamily": "mcrdb_closest_subfamily",
    "closest_pident": "mcrdb_closest_pident",
    "closest_qcov": "mcrdb_closest_qcov",
    "pident": "mcrdb_pident",
    "qcov": "mcrdb_qcov",
    "annotated_environment": "mcrdb_environment",
    # genomad_* stay as-is (tool prefix)
}

# final column order
COL_ORDER = [
    "mcrdb_id", "mcrdb_uuid",
    "mcrdb_mcr_family", "mcrdb_mcr_subfamily",
    "mcrdb_closest_family", "mcrdb_closest_subfamily", "mcrdb_closest_pident", "mcrdb_closest_qcov",
    "mcrdb_environment",
    "mcrdb_host_group", "mcrdb_host_scientific", "mcrdb_host_common",
    "mcrdb_collection_year", "mcrdb_collection_date_iso", "mcrdb_collection_date_precision",
    "mcrdb_query_accession", "mcrdb_pident", "mcrdb_qcov",
    "src_protein_accession", "src_nucleotide_accession", "src_assembly_accession",
    "src_product_name", "src_organism", "src_strain",
    "src_geo_loc_name", "src_country", "src_lat_lon",
    "src_collection_date", "src_isolation_source", "src_host",
    "src_plasmid", "src_note", "src_db_xref", "src_submitter_seqid", "src_mol_type",
    "mcrdb_source_protein_accessions", "mcrdb_source_nucleotide_accessions", "mcrdb_source_dbs",
    "src_protein_sequence", "mcrdb_query_sequence",
]


def _ver_strip(acc):
    """Version-only strip, KEEPING any RefSeq prefix — matches build_genome_database.strip_ver."""
    if not isinstance(acc, str) or not acc:
        return None
    return acc.split(".", 1)[0]


def build_genome_link(records):
    """Compatibility table for build_genome_database.py: legacy column names,
    `protein_id` = the stable mcrdb_id, one row per (source protein accession ×
    source nucleotide). The nucleotide is version-stripped but keeps its RefSeq
    prefix (e.g. NZ_KY853650), matching the genome build's strip_ver() and its
    contig keys. ALL cross-ref nucleotides are emitted (both NZ_ and plain) so the
    join hits whichever representation the genome contigs use."""
    out = []
    for r in records:
        prots = json.loads(r["mcrdb_source_protein_accessions"])
        cores = sorted({_ver_strip(n) for n in json.loads(r["mcrdb_source_nucleotide_accessions"]) if _ver_strip(n)})
        for p in prots:
            for c in cores:
                out.append({
                    "protein_id": r["mcrdb_id"],
                    "protein_accession": p,
                    "nucleotide_accession": c,
                    "assembly_accession": r.get("assembly_accession"),
                    "mcr_family": r.get("mcr_family"),
                    "mcr_subfamily": r.get("mcr_subfamily"),
                    "closest_family": r.get("closest_family"),
                    "closest_subfamily": r.get("closest_subfamily"),
                    "annotated_environment": r.get("annotated_environment"),
                })
    return out


def to_dataframe(records):
    df = pd.DataFrame(records).rename(columns=RENAME)
    # geNomad is a contig-wide annotation and lives in genomes.sqlite; it was
    # never populated for proteins, so drop the empty genomad_* columns here.
    df = df.drop(columns=[c for c in df.columns if c.startswith("genomad_")], errors="ignore")
    if "mcrdb_collection_year" in df.columns:
        df["mcrdb_collection_year"] = df["mcrdb_collection_year"].astype("Int64")  # nullable int, no 2016.0
    cols = [c for c in COL_ORDER if c in df.columns] + [c for c in df.columns if c not in COL_ORDER]
    return df[cols]


# --------------------------------------------------------------------------
# CLI / validation
# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", required=True, help="proteins.sqlite (current schema)")
    ap.add_argument("--out", help="output sqlite (optional)")
    ap.add_argument("--host-map", default=str(Path(__file__).parent / "host_normalization.csv"))
    ap.add_argument("--registry", default="/tmp/mcrdb_id_registry.tsv")
    args = ap.parse_args()

    con = sqlite3.connect(args.inp)
    con.row_factory = sqlite3.Row
    records = [dict(r) for r in con.execute("SELECT * FROM proteins")]
    con.close()
    n_in = len(records)

    deduped, folded = dedup_proteins(records)
    miss = normalize_host(deduped, load_host_map(args.host_map))
    normalize_dates(deduped)
    mint_serial_ids(deduped, args.registry)
    df = to_dataframe(deduped)

    print(f"input rows           : {n_in}")
    print(f"after dedup          : {len(deduped)}  (removed {n_in - len(deduped)}, NG_ folded {folded})")
    print(f"distinct mcrdb_id    : {df['mcrdb_id'].nunique()}")
    print(f"unmapped host values : {len(miss)} {sorted(miss)[:5]}")
    print(f"columns ({len(df.columns)}): {list(df.columns)}")
    multi = df[df['mcrdb_source_protein_accessions'].apply(lambda s: len(json.loads(s)) > 1)]
    print(f"records merging >1 accession: {len(multi)}")

    if args.out:
        link = pd.DataFrame(build_genome_link(deduped))
        out = sqlite3.connect(args.out)
        df.to_sql("proteins", out, if_exists="replace", index=False)
        out.execute("CREATE UNIQUE INDEX idx_mcrdb_id ON proteins(mcrdb_id)")
        for col in ("src_protein_accession", "mcrdb_mcr_family", "mcrdb_mcr_subfamily",
                    "mcrdb_closest_family", "mcrdb_closest_subfamily",
                    "mcrdb_closest_pident", "mcrdb_closest_qcov",
                    "src_country", "mcrdb_host_group", "mcrdb_host_common",
                    "mcrdb_environment", "mcrdb_collection_year"):
            out.execute(f"CREATE INDEX idx_{col} ON proteins({col})")
        link.to_sql("proteins_genome_link", out, if_exists="replace", index=False)
        out.execute("CREATE INDEX idx_link_pair ON proteins_genome_link(protein_accession, nucleotide_accession)")
        # full-text search index (FTS5) over the human-meaningful fields
        out.execute("DROP TABLE IF EXISTS proteins_fts")
        out.execute("CREATE VIRTUAL TABLE proteins_fts USING fts5("
                    "mcrdb_id UNINDEXED, organism, strain, host, product, country, subfamily)")
        out.execute(
            "INSERT INTO proteins_fts SELECT mcrdb_id, COALESCE(src_organism,''), "
            "COALESCE(src_strain,''), COALESCE(mcrdb_host_common,''), COALESCE(src_product_name,''), "
            "COALESCE(src_country,''), COALESCE(mcrdb_mcr_subfamily,'') FROM proteins")
        out.commit(); out.close()
        print(f"wrote {args.out}  (proteins={len(df)}, proteins_genome_link={len(link)})")


if __name__ == "__main__":
    main()
