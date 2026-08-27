# McrDB pipeline

Bioinformatics pipeline that builds the databases behind **MCRDB**, a catalogue
of mobile colistin resistance (*mcr*) genes. It starts from a set of reference
MCR proteins, finds homologues across NCBI, pulls their genomic context and
metadata, runs a panel of annotation tools, deduplicates to one row per real
biological observation, and emits the SQLite/parquet databases the web app
serves.

The companion web app lives in a separate repository (McrDB-app). The thesis
write-up is maintained alongside the thesis, not here; this repository documents
the pipeline itself in README.md and DATA.md.

## Layout

```
config.sh        single source of paths + credentials (every stage: `source config.sh`)
.env.example     copy to .env (gitignored) and fill in MGR_ROOT, NCBI key, DB paths
pipeline/        numbered SLURM stage scripts (01..36), run from the repo root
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

Run every stage from the repo root. Resources and exact parameters are in the
scripts themselves; the flank window used by the neighbourhood stages is a single
value, `FLANK_BP` in `config.sh`.

**Collecting the records.** `01_run_mmseqs` searches the reference MCR proteins
against NR with MMseqs2. `02_fetch_proteins` pulls the sequences for the hits and
`03_fetch_ipg` their Identical Protein Group metadata, which is what links one
protein to every genome carrying it. `04_dedup_ipg` removes coordinate redundancy
within an assembly. `05_fetch_nuccore_coex` fetches the GenBank records and
`06_parse_nuccore_coex` parses them into contig metadata and CDS.
`07_extract_mcr_flanks` cuts the region around each mcr gene, and
`08_annotate_nuccore_meta` normalises contig and source metadata.
`26_fetch_biosample` adds the full BioSample attributes, which is where the
coordinates and host disease come from.

**Annotating the context.** `09_annotate_contigs_{genomad,mobsuite,tncomp}` work
at contig level: plasmid, chromosome or virus from geNomad, replicon and relaxase
typing from MOB-suite, transposons and insertion sequences from TnComp.
`10_extract_proteins_from_gb_coex` and `10_split_proteins_coex` shard the CDS
proteins, then `11_annotate_proteins_{amrfinder,metgenedb,methmm,eggnog}` annotate
them. `16_annotate_coex_{amrfinder,metgenedb,methmm}` repeat the same three over
the co-occurring contigs of the same assemblies, at identical thresholds.

**Classification.** `12_extract_dedup_seqs` collects the unique sequences,
`13_AllVs116_mmseqs2` aligns every one of them against the 116 reference
prototypes, and `14_add_closest_ref_mmseqs` turns that into the closest-reference
call that each record carries. `14_annotate_ipg_dbsource` tags the DB source.
`15_multicds_assembly_check` lists rows sharing an assembly or nucleotide
accession for inspection by hand; it computes no similarity and is not part of a
standard run.

**Databases.** `17_build_protein_database` and `17_build_genome_database` assemble
the tables, `18b_refactor_proteins` does the sequence-level dedup and
normalisation and mints the stable identifiers, `18_build_sqlite_db` and
`18_build_api_files` write what the application reads, and `31_build_contig_cds`
builds the windowed CDS table the application draws gene tracks from.

**Gene neighbourhoods.** `23_flankseq_cluster` clusters the flanking proteins by
sequence into gene families, `23b_group_neighborhoods` reduces the loci to
distinct arrangements and groups them by shared family content, and
`24_clinker_groups` draws one comparison figure per group.
`35_clinker_groups_full` repeats that without the representative cap for the
groups that hold more than thirty variants. `34_flankseq_threshold_sweep` re-runs
the chain across a range of both thresholds so neither has to be taken on trust,
and `36_bigscape` cross-checks the grouping against BiG-SCAPE.

**Further analyses.** `22_vcontact` assigns viral taxonomy to the contigs geNomad
calls virus and `32_vcontact_plasmids` asks the same question of the large
plasmids, where a phage-plasmid would otherwise never be looked at.
`27_annotate_islands_dimob` calls genomic islands on the chromosomal contigs.
`28_fetch_parse_candidate_cds` gives the unassigned candidates a gene context and
`30_parse_gb_missing_cds` parses the per-contig GenBank tree that stage 06 does
not read. `33_parse_eggnog` brings the functional annotation into the database and
`29_compress_gb_archive` keeps the GenBank archive compressed. `25_summary`
recomputes the reported numbers and figures.

Stages `19`, `20` and `21` are earlier passes at neighbourhood grouping, kept for
provenance.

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
