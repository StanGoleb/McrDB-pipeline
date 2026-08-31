#!/usr/bin/env python3
from __future__ import annotations
import argparse, json, re, sqlite3
from pathlib import Path
from typing import Dict, List, Optional, Tuple
import pandas as pd

# ─────────────────────────────────────────────────────────────
# helpers
# ─────────────────────────────────────────────────────────────
def strip_ver(s):
    if s is None: return None
    s = str(s).strip()
    if not s or s.lower() == "nan": return None
    return s.split(".", 1)[0]

def midpoint(a, b):
    if a is None or b is None: return None
    return (int(a) + int(b)) // 2

def safe_float(v):
    try:
        if v is None or (isinstance(v, float) and pd.isna(v)): return None
        return float(v)
    except Exception:
        return None

def parse_protein_token(tok):
    if tok is None:
        return None, None, None, None, None
    s = str(tok).strip()
    p = s.split("|")
    prot = p[0] if len(p) > 0 else None
    contig = p[1] if len(p) > 1 else None
    nt_start = nt_end = prot_len = None
    if len(p) > 2:
        m = re.match(r"(\d+)[_\-](\d+)", p[2])
        if m:
            nt_start, nt_end = int(m.group(1)), int(m.group(2))
            diff = nt_end - nt_start
            if diff > 0:
                prot_len = diff // 3
    return prot, contig, nt_start, nt_end, prot_len

def metgenedb_gene_name(target: str) -> str:
    if not target:
        return target
    return target.split("|")[0]

def mob_contig_id(raw: str) -> Optional[str]:
    if not raw or not isinstance(raw, str):
        return None
    tok = raw.strip().split()[0]
    return tok if tok else None

# ─────────────────────────────────────────────────────────────
# DB init
# ─────────────────────────────────────────────────────────────
def init_db(path: Path):
    if path.exists(): path.unlink()
    conn = sqlite3.connect(path)
    cur = conn.cursor()
    cur.executescript("""
    CREATE TABLE assemblies(
      assembly_id TEXT PRIMARY KEY,
      ncbi_url TEXT,
      n_contigs_total INTEGER,
      n_contigs_mcr INTEGER,
      n_contigs_coex INTEGER,
      annotated_environment TEXT
    );
    CREATE TABLE contigs(
      contig_id TEXT PRIMARY KEY,
      nuc_core TEXT,
      length INTEGER,
      assembly_id TEXT,
      is_no_asm INTEGER,
      contig_class TEXT,
      has_mcr INTEGER,
      mcr_genes_count INTEGER,
      -- geNomad
      genomad_chromosome_score REAL,
      genomad_plasmid_score REAL,
      genomad_virus_score REAL,
      genomad_classification TEXT,
      -- MOBsuite
      mob_molecule_type TEXT,
      mob_primary_cluster TEXT,
      mob_secondary_cluster TEXT,
      mob_rep_type TEXT,
      mob_relaxase_type TEXT,
      mob_mpf_type TEXT,
      mob_predicted_mobility TEXT,
      mob_mash_neighbor TEXT,
      -- MGE from the MOB-suite report, a JSON list of elements
      mge_elements TEXT,
      -- TnComp, a JSON list of transposons
      tncomp_elements TEXT
    );
    CREATE TABLE hits(
      hit_uid TEXT PRIMARY KEY,
      assembly_id_or_contig TEXT,
      assembly_id TEXT,
      contig_id TEXT,
      nuc_core TEXT,
      contig_class TEXT,
      protein_key TEXT,
      protein_accession TEXT,
      hit_start INTEGER,
      hit_end INTEGER,
      gene_idx INTEGER,
      is_mcr INTEGER,
      is_arg INTEGER,
      is_mrg INTEGER,
      dist_to_nearest_mcr_idx INTEGER,
      dist_to_nearest_mcr_bp INTEGER,
      n_other_arg_contig INTEGER,
      n_other_arg_assembly INTEGER,
      n_other_mrg_contig INTEGER,
      n_other_mrg_assembly INTEGER,
      n_other_mcr_contig INTEGER,
      n_other_mcr_assembly INTEGER,
      -- MCR subfamily/family (z proteins.sqlite)
      mcr_family TEXT,
      mcr_subfamily TEXT,
      closest_family TEXT,
      closest_subfamily TEXT,
      -- AMRFinder
      amr_gene TEXT,
      amr_pident REAL,
      amr_qcov REAL,
      amr_type TEXT,
      amr_class TEXT,
      amr_subclass TEXT,
      -- MetgeneDB
      metgene_gene TEXT,
      metgene_fident REAL,
      metgene_qcov REAL,
      metgene_evalue REAL,
      metgene_bitscore REAL,
      -- MetHMM
      methmm_gene TEXT,
      methmm_evalue REAL,
      methmm_bitscore REAL,
      -- geNomad (per hit - dziedziczone z contigu)
      genomad_chromosome_score REAL,
      genomad_plasmid_score REAL,
      genomad_virus_score REAL,
      genomad_classification TEXT,
      -- ujednolicona etykieta genu
      gene_label TEXT
    );
    CREATE INDEX idx_hits_nuc       ON hits(nuc_core);
    CREATE INDEX idx_hits_contig    ON hits(contig_id);
    CREATE INDEX idx_hits_asm       ON hits(assembly_id);
    CREATE INDEX idx_hits_classes   ON hits(is_mcr,is_arg,is_mrg);
    CREATE INDEX idx_hits_dist_idx  ON hits(dist_to_nearest_mcr_idx);
    CREATE INDEX idx_hits_dist_bp   ON hits(dist_to_nearest_mcr_bp);
    CREATE INDEX idx_hits_amr_gene  ON hits(amr_gene);
    CREATE INDEX idx_hits_metgene   ON hits(metgene_gene);
    CREATE INDEX idx_hits_methmm    ON hits(methmm_gene);
    CREATE INDEX idx_hits_gene_label ON hits(gene_label);
    CREATE INDEX idx_hits_mcr_family ON hits(mcr_family);
    CREATE INDEX idx_hits_closest_family ON hits(closest_family);
    """)
    conn.commit()
    return conn

# ─────────────────────────────────────────────────────────────
# gene_label — priorytetyzowana etykieta
# ─────────────────────────────────────────────────────────────
def make_gene_label(is_mcr, mcr_subfamily, closest_subfamily,
                    amr_gene, amr_class,
                    metgene_gene, methmm_gene) -> str:
    if is_mcr:
        label = closest_subfamily or mcr_subfamily
        if label and label != "missing":
            return label
        return "MCR"
    if amr_gene:
        cls = f" ({amr_class})" if amr_class else ""
        return f"{amr_gene}{cls}"
    if metgene_gene:
        return metgene_gene
    if methmm_gene:
        return methmm_gene
    return ""

# ─────────────────────────────────────────────────────────────
# loaders
# ─────────────────────────────────────────────────────────────
def load_contig_maps(gb_root: Path, gb_coex_root: Path):
    contig_to_asm, contig_class, contig_full = {}, {}, {}
    for d in [p for p in gb_root.iterdir() if p.is_dir()]:
        asm = d.name
        is_no_asm = asm == "NO_ASM"
        for f in d.rglob("*"):
            if not f.is_file(): continue
            full, core = f.stem, strip_ver(f.stem)
            if not core: continue
            contig_full.setdefault(core, full)
            contig_to_asm[core] = None if is_no_asm else asm
            contig_class[core] = "mcr_contig"
    for d in [p for p in gb_coex_root.iterdir() if p.is_dir()]:
        asm = d.name
        for f in d.rglob("*"):
            if not f.is_file(): continue
            full, core = f.stem, strip_ver(f.stem)
            if not core: continue
            contig_full.setdefault(core, full)
            contig_to_asm.setdefault(core, asm)
            contig_class.setdefault(core, "coex_contig")
    return contig_to_asm, contig_class, contig_full

def load_contig_lengths(meta_parquet: Path, meta_coex_parquet: Path):
    lengths = {}
    for p in (meta_parquet, meta_coex_parquet):
        if p and p.exists():
            df = pd.read_parquet(p, columns=["nucleotide", "length"])
            for acc, ln in zip(df["nucleotide"], df["length"]):
                if isinstance(acc, str) and pd.notna(ln):
                    lengths[acc] = int(ln)
        else:
            print(f"[WARN] nuccore meta not found: {p}")
    print(f"[INFO] Loaded {len(lengths):,} contig lengths")
    return lengths

def load_genomad(path_tsv: Path):
    if not path_tsv.exists(): return {}
    g = pd.read_csv(path_tsv, sep="\t")
    out = {}
    for _, r in g.iterrows():
        core = strip_ver(r["seq_name"])
        c, p, v = float(r["chromosome_score"]), float(r["plasmid_score"]), float(r["virus_score"])
        cls = max([("chromosome", c), ("plasmid", p), ("virus", v)], key=lambda x: x[1])[0]
        out[core] = {"chromosome_score": c, "plasmid_score": p, "virus_score": v, "classification": cls}
    return out

def load_mobsuite(contig_report: Path, mge_report: Path):
    mob_meta = {}
    mge_meta = {}

    if contig_report.exists():
        df = pd.read_csv(contig_report, sep="\t", dtype=str)
        for _, r in df.iterrows():
            raw_id = r.get("contig_id", "")
            acc = mob_contig_id(str(raw_id))
            if not acc: continue
            core = strip_ver(acc)
            if not core: continue

            def val(col):
                v = r.get(col, "")
                if pd.isna(v) or str(v).strip() in ("", "-", "nan"): return None
                return str(v).strip()

            mob_meta[core] = {
                "mob_molecule_type":     val("molecule_type"),
                "mob_primary_cluster":   val("primary_cluster_id"),
                "mob_secondary_cluster": val("secondary_cluster_id"),
                "mob_rep_type":          val("rep_type(s)"),
                "mob_relaxase_type":     val("relaxase_type(s)"),
                "mob_mpf_type":          val("mpf_type"),
                "mob_predicted_mobility":val("predicted_mobility"),
                "mob_mash_neighbor":     val("mash_nearest_neighbor"),
            }
        print(f"[INFO] MOBsuite contig_report: {len(mob_meta)} contigs")
    else:
        print(f"[WARN] MOBsuite contig_report not found: {contig_report}")

    if mge_report.exists():
        df = pd.read_csv(mge_report, sep="\t", dtype=str)
        tmp = {}
        for _, r in df.iterrows():
            raw_id = r.get("contig_id", "")
            acc = mob_contig_id(str(raw_id))
            if not acc: continue
            core = strip_ver(acc)
            if not core: continue

            def val(col):
                v = r.get(col, "")
                if pd.isna(v) or str(v).strip() in ("", "-", "nan"): return None
                return str(v).strip()

            elem = {
                "mge_id":      val("mge_id"),
                "mge_type":    val("mge_type"),
                "mge_subtype": val("mge_subtype"),
                "start":       val("contig_start"),
                "end":         val("contig_end"),
                "pident":      val("pident"),
            }
            tmp.setdefault(core, []).append(elem)

        for core, elems in tmp.items():
            mge_meta[core] = json.dumps(elems)
        print(f"[INFO] MOBsuite mge.report: {len(mge_meta)} contigs with MGE elements")
    else:
        print(f"[WARN] MOBsuite mge.report not found: {mge_report}")

    return mob_meta, mge_meta

def load_tncomp(tncomp_dir: Path):
    out = {}
    if not tncomp_dir.exists():
        print(f"[WARN] TnComp dir not found: {tncomp_dir}")
        return out

    blastn_files = list(tncomp_dir.rglob("*.blastn")) + list(tncomp_dir.rglob("blastn/*"))
    blastn_files = [f for f in blastn_files if f.is_file()]
    print(f"[INFO] TnComp: found {len(blastn_files)} blastn files")

    tmp = {}
    for bf in blastn_files:
        try:
            with open(bf) as fh:
                for line in fh:
                    line = line.strip()
                    if not line or line.startswith("#"): continue
                    parts = line.split("\t")
                    if len(parts) < 8: continue
                    contig_raw = parts[0]
                    core = strip_ver(contig_raw)
                    if not core: continue
                    try:
                        start = int(parts[1])
                        end   = int(parts[2])
                    except ValueError:
                        continue
                    elem_info = parts[3] if len(parts) > 3 else ""
                    pident    = safe_float(parts[7]) if len(parts) > 7 else None
                    eparts = elem_info.split("|")
                    elem = {
                        "name":       eparts[0] if len(eparts) > 0 else elem_info,
                        "transposon": eparts[1] if len(eparts) > 1 else None,
                        "family":     eparts[2] if len(eparts) > 2 else None,
                        "class":      eparts[3] if len(eparts) > 3 else None,
                        "start":      start,
                        "end":        end,
                        "pident":     pident,
                    }
                    tmp.setdefault(core, []).append(elem)
        except Exception as e:
            print(f"[WARN] TnComp parse error {bf}: {e}")

    for core, elems in tmp.items():
        out[core] = json.dumps(elems)
    print(f"[INFO] TnComp: {len(out)} contigs with transposon hits")
    return out

def load_proteins(prot_sqlite: Path):
    conn = sqlite3.connect(prot_sqlite)
    # REFACTOR: read the compatibility table emitted by refactor_transform.py.
    # Same legacy column names, but protein_id = the stable mcrdb_id and one row
    # per (source protein accession x source nucleotide), so dedup is honoured and
    # hits relink to the canonical mcrdb_id. (was: FROM proteins)
    df = pd.read_sql_query("""
        SELECT protein_id, protein_accession, nucleotide_accession, assembly_accession,
               mcr_family, mcr_subfamily, closest_family, closest_subfamily,
               annotated_environment
        FROM proteins_genome_link
    """, conn)
    conn.close()
    df["nuc_core"] = df["nucleotide_accession"].map(strip_ver)
    pair_meta, mcr_by_contig, mcr_by_asm = {}, {}, {}
    annot_env_by_asm: Dict[str, Optional[str]] = {}

    for _, r in df.iterrows():
        prot = str(r["protein_accession"]) if pd.notna(r["protein_accession"]) else None
        nuc = r["nuc_core"]
        if not prot or not nuc: continue

        ann_env = r["annotated_environment"] if pd.notna(r.get("annotated_environment")) else None

        pair_meta[(prot, nuc)] = {
            "protein_id":            r["protein_id"],
            "assembly_accession":    r["assembly_accession"]    if pd.notna(r["assembly_accession"])    else None,
            "mcr_family":            r["mcr_family"]            if pd.notna(r["mcr_family"])            else None,
            "mcr_subfamily":         r["mcr_subfamily"]         if pd.notna(r["mcr_subfamily"])         else None,
            "closest_family":        r["closest_family"]        if pd.notna(r["closest_family"])        else None,
            "closest_subfamily":     r["closest_subfamily"]     if pd.notna(r["closest_subfamily"])     else None,
        }

        itm = {"protein_accession": prot, "nuc_core": nuc}
        mcr_by_contig.setdefault(nuc, []).append(itm)
        asm = r["assembly_accession"] if pd.notna(r["assembly_accession"]) else None
        if asm:
            mcr_by_asm.setdefault(asm, []).append(itm)
            # first non-null annotated_environment per assembly
            if asm not in annot_env_by_asm or annot_env_by_asm[asm] is None:
                annot_env_by_asm[asm] = ann_env

    return pair_meta, mcr_by_contig, mcr_by_asm, annot_env_by_asm

def load_cds(cds_path: Path):
    c = pd.read_parquet(cds_path)
    c["nuc_core"] = c["nuc_core"].map(strip_ver)
    for x in ("start", "end", "gene_idx"):
        c[x] = pd.to_numeric(c[x], errors="coerce")
    idx = {}
    for _, r in c.iterrows():
        prot = str(r["protein_id"]) if pd.notna(r["protein_id"]) else None
        nuc = r["nuc_core"] if pd.notna(r["nuc_core"]) else None
        if prot and nuc and (prot, nuc) not in idx:
            idx[(prot, nuc)] = {
                "start":    int(r["start"])    if pd.notna(r["start"])    else None,
                "end":      int(r["end"])      if pd.notna(r["end"])      else None,
                "gene_idx": int(r["gene_idx"]) if pd.notna(r["gene_idx"]) else None,
            }
    return idx

# ─────────────────────────────────────────────────────────────
# iterators
# ─────────────────────────────────────────────────────────────
def iter_amr(path: Path):
    df = pd.read_csv(path, sep="\t", dtype=str)
    for _, r in df.iterrows():
        prot, contig, s, e, _ = parse_protein_token(r.get("Protein id"))
        yield {
            "protein_accession": prot,
            "contig_accession":  contig,
            "nuc_core":          strip_ver(contig),
            "hit_start":         s,
            "hit_end":           e,
            "amr_gene":     r.get("Element symbol"),
            "amr_pident":   safe_float(r.get("% Identity to reference")),
            "amr_qcov":     safe_float(r.get("% Coverage of reference")),
            "amr_type":     r.get("Type"),
            "amr_class":    r.get("Class"),
            "amr_subclass": r.get("Subclass"),
        }

def iter_metgenedb(path: Path):
    cols = ["query", "target", "fident", "alnlen", "mismatch", "gapopen",
            "qstart", "qend", "tstart", "tend", "evalue", "bits"]
    df = pd.read_csv(path, sep="\t", header=None, names=cols, dtype=str)
    for _, r in df.iterrows():
        prot, contig, nt_start, nt_end, prot_len = parse_protein_token(r["query"])
        qstart = safe_float(r.get("qstart"))
        qend   = safe_float(r.get("qend"))
        qcov   = None
        if qstart is not None and qend is not None and prot_len and prot_len > 0:
            qcov = round((qend - qstart + 1) / prot_len, 4)
        yield {
            "protein_accession": prot,
            "contig_accession":  contig,
            "nuc_core":          strip_ver(contig),
            "hit_start":         nt_start,
            "hit_end":           nt_end,
            "evalue_sort":       safe_float(r.get("evalue")),
            "metgene_gene":      metgenedb_gene_name(r.get("target")),
            "metgene_fident":    safe_float(r.get("fident")),
            "metgene_qcov":      qcov,
            "metgene_evalue":    safe_float(r.get("evalue")),
            "metgene_bitscore":  safe_float(r.get("bits")),
        }

def iter_methmm(path: Path):
    cols = ["target_name", "target_accession", "query_name", "query_accession",
            "full_evalue", "full_score", "full_bias",
            "best1_evalue", "best1_score", "best1_bias",
            "exp", "reg", "clu", "ov", "env", "dom", "rep", "inc", "description"]
    df = pd.read_csv(path, sep=r"\s+", comment="#", header=None,
                     engine="python", names=cols, dtype=str)
    for _, r in df.iterrows():
        prot, contig, s, e, _ = parse_protein_token(r.get("target_name"))
        ev = r.get("best1_evalue") or r.get("full_evalue")
        bs = r.get("best1_score")  or r.get("full_score")
        yield {
            "protein_accession": prot,
            "contig_accession":  contig,
            "nuc_core":          strip_ver(contig),
            "hit_start":         s,
            "hit_end":           e,
            "evalue_sort":       safe_float(ev),
            "methmm_gene":       r.get("query_name"),
            "methmm_evalue":     safe_float(ev),
            "methmm_bitscore":   safe_float(bs),
        }

# ─────────────────────────────────────────────────────────────
# agregacja loci
# ─────────────────────────────────────────────────────────────
def build_locus_map(args):
    loci = {}

    def get_or_create(prot, nuc):
        k = (prot, nuc)
        if k not in loci:
            loci[k] = {"amr": None, "metgene": None, "methmm": None,
                       "hit_start": None, "hit_end": None, "contig_class": None}
        return loci[k]

    def update_coords(entry, h, cclass):
        if entry["hit_start"] is None and h.get("hit_start") is not None:
            entry["hit_start"] = h["hit_start"]
            entry["hit_end"]   = h["hit_end"]
        if entry["contig_class"] is None:
            entry["contig_class"] = cclass

    print("[INFO] Loading AMRFinder (mcr)...")
    for f in sorted(Path(args.amrfinder_dir).glob("*.tsv")):
        for h in iter_amr(f):
            prot, nuc = h["protein_accession"], h["nuc_core"]
            if not prot or not nuc: continue
            e = get_or_create(prot, nuc)
            update_coords(e, h, "mcr_contig")
            old = e["amr"]
            if old is None or (h["amr_pident"] or 0) > (old["amr_pident"] or 0):
                e["amr"] = h

    print("[INFO] Loading AMRFinder (coex)...")
    for f in sorted(Path(args.amrfinder_coex_dir).glob("*.tsv")):
        for h in iter_amr(f):
            prot, nuc = h["protein_accession"], h["nuc_core"]
            if not prot or not nuc: continue
            e = get_or_create(prot, nuc)
            update_coords(e, h, "coex_contig")
            old = e["amr"]
            if old is None or (h["amr_pident"] or 0) > (old["amr_pident"] or 0):
                e["amr"] = h

    print("[INFO] Loading MetgeneDB (mcr)...")
    if Path(args.metgenedb_file).exists():
        for h in iter_metgenedb(Path(args.metgenedb_file)):
            prot, nuc = h["protein_accession"], h["nuc_core"]
            if not prot or not nuc: continue
            e = get_or_create(prot, nuc)
            update_coords(e, h, "mcr_contig")
            old = e["metgene"]
            ev_new = h["evalue_sort"] if h["evalue_sort"] is not None else 1e300
            ev_old = old["evalue_sort"] if (old and old["evalue_sort"] is not None) else 1e300
            if old is None or ev_new < ev_old:
                e["metgene"] = h

    print("[INFO] Loading MetgeneDB (coex)...")
    if Path(args.metgenedb_coex_file).exists():
        for h in iter_metgenedb(Path(args.metgenedb_coex_file)):
            prot, nuc = h["protein_accession"], h["nuc_core"]
            if not prot or not nuc: continue
            e = get_or_create(prot, nuc)
            update_coords(e, h, "coex_contig")
            old = e["metgene"]
            ev_new = h["evalue_sort"] if h["evalue_sort"] is not None else 1e300
            ev_old = old["evalue_sort"] if (old and old["evalue_sort"] is not None) else 1e300
            if old is None or ev_new < ev_old:
                e["metgene"] = h

    print("[INFO] Loading MetHMM (mcr)...")
    if Path(args.methmm_file).exists():
        for h in iter_methmm(Path(args.methmm_file)):
            prot, nuc = h["protein_accession"], h["nuc_core"]
            if not prot or not nuc: continue
            e = get_or_create(prot, nuc)
            update_coords(e, h, "mcr_contig")
            old = e["methmm"]
            ev_new = h["evalue_sort"] if h["evalue_sort"] is not None else 1e300
            ev_old = old["evalue_sort"] if (old and old["evalue_sort"] is not None) else 1e300
            if old is None or ev_new < ev_old:
                e["methmm"] = h

    print("[INFO] Loading MetHMM (coex)...")
    for f in sorted(Path(args.methmm_coex_dir).glob("*.tbl")):
        for h in iter_methmm(f):
            prot, nuc = h["protein_accession"], h["nuc_core"]
            if not prot or not nuc: continue
            e = get_or_create(prot, nuc)
            update_coords(e, h, "coex_contig")
            old = e["methmm"]
            ev_new = h["evalue_sort"] if h["evalue_sort"] is not None else 1e300
            ev_old = old["evalue_sort"] if (old and old["evalue_sort"] is not None) else 1e300
            if old is None or ev_new < ev_old:
                e["methmm"] = h

    print(f"[INFO] Total unique loci: {len(loci):,}")
    return loci

# ─────────────────────────────────────────────────────────────
# main
# ─────────────────────────────────────────────────────────────
def main(args):
    contig_to_asm, contig_class_map, contig_full = load_contig_maps(
        Path(args.gb_root), Path(args.gb_coex_root))
    contig_len = load_contig_lengths(Path(args.nuccore_meta), Path(args.nuccore_meta_coex))
    genomad    = load_genomad(Path(args.genomad_tsv))
    pair_meta, mcr_by_contig, mcr_by_asm, annot_env_by_asm = load_proteins(Path(args.proteins_sqlite))
    cds_idx    = load_cds(Path(args.cds_parquet))

    mob_meta, mge_meta = load_mobsuite(
        Path(args.mobsuite_contig_report),
        Path(args.mobsuite_mge_report),
    )
    tncomp_meta = load_tncomp(Path(args.tncomp_dir))

    conn = init_db(Path(args.out_sqlite))
    cur  = conn.cursor()

    # ── contigs + assemblies ──────────────────────────────────
    asm_counts = {}
    contig_rows = []
    for nuc, full in contig_full.items():
        asm    = contig_to_asm.get(nuc)
        cclass = contig_class_map.get(nuc, "unknown")
        g      = genomad.get(nuc, {})
        mcrs   = mcr_by_contig.get(nuc, [])
        mob    = mob_meta.get(nuc, {})
        contig_rows.append((
            full, nuc, contig_len.get(full), asm, 1 if asm is None else 0, cclass,
            1 if mcrs else 0, len(mcrs),
            # genomad
            g.get("chromosome_score"), g.get("plasmid_score"),
            g.get("virus_score"),      g.get("classification"),
            # mobsuite
            mob.get("mob_molecule_type"),
            mob.get("mob_primary_cluster"),
            mob.get("mob_secondary_cluster"),
            mob.get("mob_rep_type"),
            mob.get("mob_relaxase_type"),
            mob.get("mob_mpf_type"),
            mob.get("mob_predicted_mobility"),
            mob.get("mob_mash_neighbor"),
            # mge + tncomp (JSON)
            mge_meta.get(nuc),
            tncomp_meta.get(nuc),
        ))
        if asm:
            d = asm_counts.setdefault(asm, {"total": 0, "mcr": 0, "coex": 0})
            d["total"] += 1
            if cclass == "mcr_contig":    d["mcr"]  += 1
            elif cclass == "coex_contig": d["coex"] += 1

    cur.executemany("""INSERT INTO contigs
      (contig_id,nuc_core,length,assembly_id,is_no_asm,contig_class,has_mcr,mcr_genes_count,
       genomad_chromosome_score,genomad_plasmid_score,genomad_virus_score,genomad_classification,
       mob_molecule_type,mob_primary_cluster,mob_secondary_cluster,
       mob_rep_type,mob_relaxase_type,mob_mpf_type,mob_predicted_mobility,mob_mash_neighbor,
       mge_elements,tncomp_elements)
      VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)""", contig_rows)

    cur.executemany("""INSERT INTO assemblies
      (assembly_id,ncbi_url,n_contigs_total,n_contigs_mcr,n_contigs_coex,annotated_environment)
      VALUES (?,?,?,?,?,?)""",
      [(a, f"https://www.ncbi.nlm.nih.gov/assembly/{a}/",
        d["total"], d["mcr"], d["coex"], annot_env_by_asm.get(a)) for a, d in asm_counts.items()])
    conn.commit()

    # ── hits ─────────────────────────────────────────────────
    loci  = build_locus_map(args)
    rows  = []
    basis = []
    i     = 0

    for (prot, nuc), entry in loci.items():
        i += 1
        amr     = entry["amr"]     or {}
        metgene = entry["metgene"] or {}
        methmm  = entry["methmm"]  or {}

        contig        = contig_full.get(nuc, nuc)
        asm           = contig_to_asm.get(nuc)
        asm_or_contig = asm if asm else contig
        cclass        = entry["contig_class"] or contig_class_map.get(nuc, "unknown")

        pmeta       = pair_meta.get((prot, nuc), {})
        protein_key = pmeta.get("protein_id")
        cds         = cds_idx.get((prot, nuc), {})

        hs       = entry["hit_start"] or cds.get("start")
        he       = entry["hit_end"]   or cds.get("end")
        gene_idx = cds.get("gene_idx")

        is_mcr = 1 if (prot, nuc) in pair_meta else 0
        is_arg = 1 if (amr and not is_mcr) else 0
        # Exclude non-metal multidrug/antibiotic efflux HMM profiles
        # (Multidrug_efflux_*, Multidrug_resistance_*) that are homologous to
        # antibiotic efflux pumps (e.g. tet(A)) and wrongly flag them as metal.
        is_mrg = 1 if (methmm and not is_mcr and not str(methmm.get("methmm_gene") or "").startswith("Multidrug_")) else 0

        min_dist_idx = min_dist_bp = None
        if is_mcr:
            min_dist_idx = min_dist_bp = 0
        else:
            hmid = midpoint(hs, he)
            for m in mcr_by_contig.get(nuc, []):
                mcds = cds_idx.get((m["protein_accession"], m["nuc_core"]), {})
                mg   = mcds.get("gene_idx")
                mmid = midpoint(mcds.get("start"), mcds.get("end"))
                if gene_idx is not None and mg is not None:
                    d = abs(gene_idx - mg)
                    if min_dist_idx is None or d < min_dist_idx:
                        min_dist_idx = d
                if hmid is not None and mmid is not None:
                    d = abs(hmid - mmid)
                    if min_dist_bp is None or d < min_dist_bp:
                        min_dist_bp = d

        g = genomad.get(nuc, {})

        mcr_family        = pmeta.get("mcr_family")
        mcr_subfamily     = pmeta.get("mcr_subfamily")
        closest_family    = pmeta.get("closest_family")
        closest_subfamily = pmeta.get("closest_subfamily")

        gene_label = make_gene_label(
            is_mcr, mcr_subfamily, closest_subfamily,
            amr.get("amr_gene"), amr.get("amr_class"),
            metgene.get("metgene_gene"), methmm.get("methmm_gene"),
        )

        hit_uid = f"hit_{i:012d}"

        rows.append((
            hit_uid, asm_or_contig, asm, contig, nuc, cclass,
            protein_key, prot,
            int(hs) if hs is not None else None,
            int(he) if he is not None else None,
            int(gene_idx) if gene_idx is not None else None,
            is_mcr, is_arg, is_mrg,
            min_dist_idx, min_dist_bp,
            0, 0, 0, 0, 0, 0,
            mcr_family, mcr_subfamily, closest_family, closest_subfamily,
            amr.get("amr_gene"),    amr.get("amr_pident"),  amr.get("amr_qcov"),
            amr.get("amr_type"),    amr.get("amr_class"),   amr.get("amr_subclass"),
            metgene.get("metgene_gene"),    metgene.get("metgene_fident"),
            metgene.get("metgene_qcov"),    metgene.get("metgene_evalue"),
            metgene.get("metgene_bitscore"),
            methmm.get("methmm_gene"), methmm.get("methmm_evalue"), methmm.get("methmm_bitscore"),
            g.get("chromosome_score"), g.get("plasmid_score"),
            g.get("virus_score"),      g.get("classification"),
            gene_label,
        ))
        basis.append((hit_uid, asm_or_contig, contig, is_arg, is_mrg, is_mcr))

        if len(rows) >= 20000:
            _insert_hits(cur, rows); conn.commit(); rows = []

    if rows:
        _insert_hits(cur, rows); conn.commit()

    # ── n_other_* counts ─────────────────────────────────────
    b = pd.DataFrame(basis, columns=["hit_uid", "asm_or_contig", "contig_id",
                                     "is_arg", "is_mrg", "is_mcr"])
    contig_agg = b.groupby("contig_id")[["is_arg","is_mrg","is_mcr"]].sum().to_dict("index")
    asm_agg    = b.groupby("asm_or_contig")[["is_arg","is_mrg","is_mcr"]].sum().to_dict("index")
    upd = []
    for _, r in b.iterrows():
        c = contig_agg.get(r["contig_id"],    {"is_arg":0,"is_mrg":0,"is_mcr":0})
        a = asm_agg.get(r["asm_or_contig"],   {"is_arg":0,"is_mrg":0,"is_mcr":0})
        upd.append((
            int(c["is_arg"] - r["is_arg"]),  int(a["is_arg"] - r["is_arg"]),
            int(c["is_mrg"] - r["is_mrg"]),  int(a["is_mrg"] - r["is_mrg"]),
            int(c["is_mcr"] - r["is_mcr"]),  int(a["is_mcr"] - r["is_mcr"]),
            r["hit_uid"],
        ))
    cur.executemany("""UPDATE hits SET
      n_other_arg_contig=?, n_other_arg_assembly=?,
      n_other_mrg_contig=?, n_other_mrg_assembly=?,
      n_other_mcr_contig=?, n_other_mcr_assembly=?
      WHERE hit_uid=?""", upd)
    conn.commit()

    print("Done.")
    print("assemblies:", cur.execute("SELECT COUNT(*) FROM assemblies").fetchone()[0])
    print("contigs:",    cur.execute("SELECT COUNT(*) FROM contigs").fetchone()[0])
    print("hits:",       cur.execute("SELECT COUNT(*) FROM hits").fetchone()[0])
    conn.close()

def _insert_hits(cur, rows):
    cur.executemany("""INSERT INTO hits(
      hit_uid,assembly_id_or_contig,assembly_id,contig_id,nuc_core,contig_class,
      protein_key,protein_accession,hit_start,hit_end,gene_idx,
      is_mcr,is_arg,is_mrg,dist_to_nearest_mcr_idx,dist_to_nearest_mcr_bp,
      n_other_arg_contig,n_other_arg_assembly,
      n_other_mrg_contig,n_other_mrg_assembly,
      n_other_mcr_contig,n_other_mcr_assembly,
      mcr_family,mcr_subfamily,closest_family,closest_subfamily,
      amr_gene,amr_pident,amr_qcov,amr_type,amr_class,amr_subclass,
      metgene_gene,metgene_fident,metgene_qcov,metgene_evalue,metgene_bitscore,
      methmm_gene,methmm_evalue,methmm_bitscore,
      genomad_chromosome_score,genomad_plasmid_score,genomad_virus_score,genomad_classification,
      gene_label
    ) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)""",
    rows)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--gb_root",                default="data/nuccore/gb")
    ap.add_argument("--gb_coex_root",           default="data/nuccore/gb_coex")
    ap.add_argument("--amrfinder_dir",          default="data/results/amrfinder")
    ap.add_argument("--amrfinder_coex_dir",     default="data/results/amrfinder_coex")
    ap.add_argument("--metgenedb_file",         default="data/results/metgenedb/proteins_vs_metgenedb.m8")
    ap.add_argument("--metgenedb_coex_file",    default="data/results/metgenedb_coex/proteins_vs_metgenedb.m8")
    ap.add_argument("--methmm_file",            default="data/results/methmm/methmm_all_vs_all.tbl")
    ap.add_argument("--methmm_coex_dir",        default="data/results/methmm_coex")
    ap.add_argument("--proteins_sqlite",        default="data/results/extracted_metadata/proteins_v2.sqlite")
    ap.add_argument("--cds_parquet",            default="data/assemblies/parsed/cds_features_annotated.parquet")
    ap.add_argument("--nuccore_meta",           default="data/assemblies/parsed/nuccore_meta.parquet")
    ap.add_argument("--nuccore_meta_coex",      default="data/assemblies/parsed_coex/nuccore_meta.parquet")
    ap.add_argument("--genomad_tsv",            default="data/results/genomad/nuccore_contigs_aggregated_classification/nuccore_contigs_aggregated_classification.tsv")
    ap.add_argument("--mobsuite_contig_report", default="data/results/mobsuite/contig_report.txt")
    ap.add_argument("--mobsuite_mge_report",    default="data/results/mobsuite/mge.report.txt")
    ap.add_argument("--tncomp_dir",             default="data/results/tncomp")
    ap.add_argument("--out_sqlite",             default="data/results/genomes/genomes_v4.sqlite")
    args = ap.parse_args()
    main(args)
