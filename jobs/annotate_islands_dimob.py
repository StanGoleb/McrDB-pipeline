"""Genomic islands around chromosomal mcr, with IslandPath-DIMOB.

Islands are a chromosomal concept and DIMOB needs enough sequence to estimate
dinucleotide bias, so only mcr contigs that geNomad called chromosome and that
are at least MIN_LEN long are run. Plasmid contigs are deliberately excluded.

Outputs (into $RESULTS/islands):
    islands.tsv          every island call: contig, start, end, length
    mcr_in_islands.tsv   one row per mcr CDS, with the island it falls in (if any)
    summary.txt          counts used in the thesis text

Run through pipeline/26_annotate_islands_dimob.sh.
"""
import glob
import os
import shutil
import sqlite3
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor

DATA = os.environ.get("DATA") or sys.exit("DATA not set - source config.sh first")
RESULTS = os.environ.get("RESULTS", os.path.join(DATA, "results"))
GB_DIR = os.path.join(DATA, "nuccore", "gb")
OUTDIR = os.path.join(RESULTS, "islands")
GFF_DIR = os.path.join(OUTDIR, "gff")

# The database the deployed app is built from; override to re-run on another one.
GENOMES_DB = os.environ.get("ISLANDS_DB", os.path.join(RESULTS, "genomes", "genomes_v4.sqlite"))
TARGETS_TSV = os.environ.get("ISLANDS_TARGETS", os.path.join(OUTDIR, "island_targets.tsv"))
MIN_LEN = int(os.environ.get("ISLANDS_MIN_LEN", 500_000))
THREADS = int(os.environ.get("SLURM_NTASKS") or os.environ.get("ISLANDS_THREADS") or 8)


def targets():
    """Chromosomal mcr contigs to run, as (nuc_core, assembly, length, [(mcr_start, mcr_end)]).

    Contig length and CDS coordinates are added to the genome database only at
    the app-build stage, so genomes_v4.sqlite here has neither. The target list
    is therefore prepared from the deployed database and shipped alongside as a
    TSV; the direct-from-database path is kept for when this runs against a
    build that does carry those columns.
    """
    if os.path.exists(TARGETS_TSV):
        by_contig = {}
        with open(TARGETS_TSV) as fh:
            next(fh)
            for line in fh:
                nuc, asm, length, ms, me = line.rstrip("\n").split("\t")[:5]
                rec = by_contig.setdefault(nuc, (nuc, asm, int(length), []))
                rec[3].append((int(ms), int(me)))
        out = sorted(by_contig.values(), key=lambda r: -r[2])
        print(f"[islands] targets from {TARGETS_TSV}", flush=True)
        return out

    db = sqlite3.connect(f"file:{GENOMES_DB}?mode=ro", uri=True)
    rows = db.execute(
        """SELECT c.nuc_core, c.assembly_id, c.length
           FROM contigs c
           WHERE c.has_mcr = 1
             AND c.genomad_classification = 'chromosome'
             AND c.length >= ?
           ORDER BY c.length DESC""", (MIN_LEN,)).fetchall()
    mcr = {}
    for nuc, start, end in db.execute(
            "SELECT nuc_core, start, end FROM contig_cds WHERE is_mcr = 1"):
        mcr.setdefault(nuc, []).append((start, end))
    db.close()
    return [(n, a, l, mcr.get(n, [])) for n, a, l in rows if mcr.get(n)]


def gb_path(assembly, nuc_core):
    """Locate the GenBank file for a contig.

    Contigs that reached the database through a direct nuccore fetch rather than
    an assembly have no assembly_id, and their records are filed under NO_ASM
    instead of an accession directory. Building the path from the empty
    assembly_id sent those lookups to a directory that does not exist and
    reported them as missing records - 288 chromosomal mcr contigs that do have
    a GenBank file were skipped that way.
    """
    dirs = [assembly] if assembly else []
    dirs.append("NO_ASM")
    for d in dirs:
        for pattern in (f"{nuc_core}.*.gb", f"{nuc_core}.gb"):
            hits = glob.glob(os.path.join(GB_DIR, d, pattern))
            if hits:
                return hits[0]
    return None


def run_one(task):
    nuc, assembly, length, _ = task
    src = gb_path(assembly, nuc)
    if src is None:
        return nuc, "no_genbank", []
    out = os.path.join(GFF_DIR, f"{nuc}.gff")
    if os.path.exists(out) and os.path.getsize(out) > 0:
        return nuc, "cached", parse_gff(out)
    work = tempfile.mkdtemp(prefix=f"dimob_{nuc}_")
    try:
        local = os.path.join(work, os.path.basename(src))
        shutil.copyfile(src, local)
        proc = subprocess.run(["islandpath", local, out],
                              cwd=work, capture_output=True, text=True, timeout=1800)
        if proc.returncode != 0 or not os.path.exists(out):
            return nuc, f"failed_rc{proc.returncode}", []
        return nuc, "ok", parse_gff(out)
    except subprocess.TimeoutExpired:
        return nuc, "timeout", []
    except Exception as exc:                                  # noqa: BLE001
        return nuc, f"error_{type(exc).__name__}", []
    finally:
        shutil.rmtree(work, ignore_errors=True)


def parse_gff(path):
    out = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) >= 5 and f[2] == "genomic_island":
                out.append((int(f[3]), int(f[4])))
    return out


def main():
    os.makedirs(GFF_DIR, exist_ok=True)
    tasks = targets()
    print(f"[islands] {len(tasks)} chromosomal mcr contigs >= {MIN_LEN:,} bp", flush=True)

    results = {}
    status = {}
    with ProcessPoolExecutor(max_workers=THREADS) as pool:
        for i, (nuc, st, islands) in enumerate(pool.map(run_one, tasks, chunksize=1), 1):
            results[nuc] = islands
            status[st] = status.get(st, 0) + 1
            if i % 50 == 0:
                print(f"[islands] {i}/{len(tasks)}  {status}", flush=True)

    with open(os.path.join(OUTDIR, "islands.tsv"), "w") as fh:
        fh.write("nuc_core\tisland_start\tisland_end\tisland_length\n")
        for nuc, islands in results.items():
            for s, e in islands:
                fh.write(f"{nuc}\t{s}\t{e}\t{e - s + 1}\n")

    n_mcr = n_in = 0
    contigs_with_mcr_island = set()
    with open(os.path.join(OUTDIR, "mcr_in_islands.tsv"), "w") as fh:
        fh.write("nuc_core\tassembly\tmcr_start\tmcr_end\tin_island\tisland_start\tisland_end\n")
        for nuc, assembly, _, mcrs in tasks:
            for ms, me in mcrs:
                n_mcr += 1
                hit = next(((s, e) for s, e in results.get(nuc, [])
                            if not (me < s or ms > e)), None)
                if hit:
                    n_in += 1
                    contigs_with_mcr_island.add(nuc)
                fh.write(f"{nuc}\t{assembly}\t{ms}\t{me}\t{int(bool(hit))}\t"
                         f"{hit[0] if hit else ''}\t{hit[1] if hit else ''}\n")

    ok = status.get("ok", 0) + status.get("cached", 0)
    total_islands = sum(len(v) for v in results.values())
    lines = [
        f"contigs attempted            {len(tasks)}",
        f"contigs with island calls    {ok}",
        f"status breakdown             {status}",
        f"islands called (total)       {total_islands}",
        f"mcr CDS examined             {n_mcr}",
        f"mcr CDS inside an island     {n_in} ({n_in / n_mcr * 100:.1f}%)" if n_mcr else "",
        f"contigs w/ mcr in an island  {len(contigs_with_mcr_island)}",
    ]
    text = "\n".join(x for x in lines if x)
    with open(os.path.join(OUTDIR, "summary.txt"), "w") as fh:
        fh.write(text + "\n")
    print("[islands] done\n" + text, flush=True)


if __name__ == "__main__":
    main()
