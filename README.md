# McrDB pipeline

Bioinformatics pipeline that builds the databases behind **MCRDB**, a catalogue
of mobile colistin resistance (*mcr*) genes. It starts from a set of reference
MCR proteins, finds homologues across NCBI, pulls their genomic context and
metadata, runs a panel of annotation tools, deduplicates to one row per real
biological observation, and emits the SQLite/parquet databases the web app
serves.

The companion web app lives in a separate repository (MCRDB-app).

## Layout

```
config.sh        single source of paths + credentials (every stage: `source config.sh`)
.env.example     copy to .env (gitignored) and fill in MGR_ROOT, NCBI key, DB paths
pipeline/        numbered SLURM stage scripts (01..18b), run from the repo root
jobs/            python invoked by the stages
checks/          lightweight single-pass completeness checks (run between stages)
archive/         superseded / exploratory scripts kept for provenance (not the pipeline)
utils/           one-off helpers and figures
```

Data is **not** in git (hundreds of GB); see [DATA.md](DATA.md).

## Setup

```bash
cp .env.example .env          # then edit: MGR_ROOT, NCBI_API_KEY, EDIRECT_EMAIL, *_DB paths, CONDA_SH
```

Conda environments used by the stages: `mgr` (default), `amr_env` (AMRFinderPlus),
`eggnog`, `mob` (MOB-suite), `tncomp` (TnComp_finder). External reference
databases (NR, AMRFinderPlus, MetGeneDB, MOB-suite, eggNOG, geNomad, MetHMM) are
referenced through `*_DB` variables in `.env` - see DATA.md for what to download.

Run every stage **from the repo root** so `source config.sh`, relative `logs/`
paths, and `python3 jobs/...` resolve, e.g. `sbatch pipeline/03_fetch_ipg.sh`.

## Stages

| # | script | purpose |
|---|--------|---------|
| 01 | `01_run_mmseqs.sh` | search the reference MCR proteins against NR (MMseqs2) |
| 02 | `02_fetch_proteins.sh` | fetch protein sequences for the MMseqs hits |
| 03 | `03_fetch_ipg.sh` | fetch Identical Protein Group (IPG) metadata from NCBI |
| -> | `checks/check_ipg_completeness.py` | every queried protein has an IPG record |
| 04 | `04_dedup_ipg.sh` | conservative IPG-level dedup (`jobs/dedup_ipg.py`, see below) |
| 05 | `05_fetch_nuccore_coex.sh` | fetch GenBank records for the deduped nucleotides *(coex)* |
| -> | `checks/check_nuccore_completeness.py` | every nucleotide has a fetched GB file |
| 06 | `06_parse_nuccore_coex.sh` | parse GenBank into contig metadata + CDS *(coex)* |
| -> | `checks/check_parse_consistency.py` | parse covers the fetch, no orphans |
| 07 | `07_extract_mcr_flanks.sh` | extract flanking regions around each *mcr* gene |
| 08 | `08_annotate_nuccore_meta.sh` | normalise contig / source metadata |
| 09 | `09_annotate_contigs_{genomad,mobsuite,tncomp}.sh` | contig-level: plasmid/chromosome/virus (geNomad), plasmid typing (MOB-suite), transposons (TnComp) |
| 10 | `10_extract_proteins_from_gb_coex.sh` + `10_split_proteins_coex.sh` | extract + shard CDS proteins for annotation *(coex)* |
| 11 | `11_annotate_proteins_{amrfinder,eggnog,metgenedb,methmm}.sh` | per-protein AMR / function annotation |
| 12 | `12_extract_dedup_seqs.sh` | collect the unique protein/nucleotide sequences |
| 13 | `13_AllVs116_mmseqs2.sh` | align all candidates against the 116 reference MCRs |
| 14 | `14_add_closest_ref_mmseqs.sh` + `14_annotate_ipg_dbsource.sh` | closest reference call + DB-source (RefSeq/INSDC) tag |
| 15 | `15_multicds_assembly_check.sh` | verify completeness of multi-CDS (multi-*mcr*) contigs |
| 16 | `16_annotate_coex_{amrfinder,metgenedb,methmm}.sh` | annotate the co-existing (multi-*mcr*) proteins *(coex)* |
| 17 | `17_build_protein_database.sh` + `17_build_genome_database.sh` | assemble the protein + genome metadata tables |
| 18 | `18_build_sqlite_db.sh` + `18_build_api_files.sh` | write the SQLite DBs / API files |
| 18b | `18b_refactor_proteins.sh` | final dedup + normalisation + stable IDs (`jobs/refactor_transform.py`) |

**coex branch.** Stages tagged *(coex)* handle contigs carrying more than one
*mcr* gene (co-existing genes). It is part of the standard run, not optional.

## Deduplication (two layers)

A *duplicate* is the same biological observation recorded more than once (NCBI's
RefSeq/INSDC double bookkeeping, or IPG expansion). The same gene in **different
isolates** is a *clone* and is kept.

1. **IPG layer - `jobs/dedup_ipg.py` (stage 04), conservative.** Within one
   physical assembly (`asm_core` = the numeric core shared by a `GCF_`/`GCA_`
   pair): when the same locus exists as both RefSeq (GCF/NZ_) and GenBank
   (GCA), keep RefSeq and drop GenBank; collapse the same locus repeated across
   WGS contigs of one assembly to a single row. A GenBank row is only dropped
   when its RefSeq twin is present, so no gene is ever lost. Different
   `asm_core` (different isolate) is never collapsed. Rows without an assembly
   are passed through untouched.
2. **Sequence layer - `jobs/refactor_transform.py` (stage 18b), authoritative.**
   Collapses to one canonical row per (`protein_sequence`, nucleotide core),
   preferring RefSeq genomic > INSDC > RefSeqGene. All collapsed accessions are
   preserved as JSON cross-references, so nothing is lost.

## Checks

The `checks/` scripts are fast, read-only, and exit non-zero on a gap, so the
pipeline stops at the stage that broke instead of needing a separate repair
phase later. Run each right after its stage (see the table). The historical
audit/repair scripts are kept in `archive/` for reference.
