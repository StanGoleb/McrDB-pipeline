# McrDB pipeline

Builds the databases behind **MCRDB**, a catalogue of mobile colistin resistance
(*mcr*) genes and their genomic context. Searches NCBI from the MCR reference
prototypes, recovers each homologue's genome, annotates the contig and the genes
around it, deduplicates to one row per observation, and writes SQLite.

The web application is a separate repository (McrDB-app).

## Outputs

| file | contents |
|------|----------|
| `proteins.sqlite` | one row per deduplicated mcr protein record: family and subfamily call, closest reference, host taxonomy, geography, collection date |
| `genomes.sqlite` | contigs, assemblies, annotation hits, windowed CDS table, neighbourhood groups and variants, genomic islands |
| `mmseqs_index.sqlite` | every alignment against the 116 reference prototypes |
| `clinker_groups/` | one interactive locus comparison figure per neighbourhood group |

## Pipeline

![The pipeline as a directed graph](docs/figures/fig27_pipeline.png)

Stages are numbered SLURM scripts, run from the repository root. Each sources
`config.sh`, activates its conda environment and calls Python in `jobs/`. The
number is the order; phases are sequential, stages within a phase independent
unless stated. Regenerate the figure with
`python3 utils/make_pipeline_figure.py docs/figures`.

### 1. Collecting the records

| stage | tool | what it does | parameters |
|-------|------|--------------|------------|
| `01_run_mmseqs` | MMseqs2 | search MCR prototypes against nr | `-s 7.5 --min-seq-id 0.4 -c 0.7`, cov-mode 1 |
| `02_fetch_proteins` | NCBI eutils | sequence of every hit | |
| `03_fetch_ipg` | NCBI eutils | Identical Protein Group per protein | |
| `04_dedup_ipg` | | collapse coordinate redundancy within an assembly | see Deduplication |
| `05_fetch_nuccore_coex` | NCBI eutils | GenBank record of every carrying contig | |
| `06_parse_nuccore_coex` | Biopython | contig metadata and CDS | |
| `07_extract_mcr_flanks` | | region around each mcr gene | `FLANK_BP` = 10 kb either side |
| `08_annotate_nuccore_meta` | | normalise contig and source metadata | |
| `26_fetch_biosample` | NCBI eutils | host, isolation source, geography, collection date | |

Stage 01 defines the candidate set. The family call is made at stage 14 against
the reference prototypes.

### 2. Annotating the genomic context

| stage | tool | what it does | parameters |
|-------|------|--------------|------------|
| `09_annotate_contigs_genomad` | geNomad | chromosome / plasmid / virus per contig | `end-to-end`, 24 threads |
| `09_annotate_contigs_mobsuite` | MOB-suite | replicon type, relaxase, MPF system | |
| `09_annotate_contigs_tncomp` | TnComp_finder | transposons and insertion sequences | |
| `10_extract_proteins_from_gb_coex`, `10_split_proteins_coex` | | shard CDS proteins | batches of 10,000 |
| `11_annotate_proteins_amrfinder` | AMRFinderPlus | resistance genes | protein mode `-p` |
| `11_annotate_proteins_metgenedb` | MMseqs2 | metal resistance genes vs MetGeneDB | |
| `11_annotate_proteins_methmm` | HMMER `hmmsearch` | metal resistance profiles | `-E 1e-5` |
| `11_annotate_proteins_eggnog` | eggNOG-mapper | orthology and functional categories | |
| `16_annotate_coex_*` | | stages 11 repeated over co-occurring contigs | identical thresholds |
| `27_annotate_islands_dimob` | IslandPath-DIMOB | genomic islands on chromosomal contigs | |
| `33_parse_eggnog` | | reduce eggNOG output to joinable fields | |

### 3. Classifying each record

| stage | tool | what it does | parameters |
|-------|------|--------------|------------|
| `12_extract_dedup_seqs` | | distinct sequences | |
| `13_AllVs116_mmseqs2` | MMseqs2 | every distinct sequence against 116 prototypes | `--alignment-mode 3`, global |
| `14_add_closest_ref_mmseqs` | | closest-reference call per record | |
| `14_annotate_ipg_dbsource` | | source database per accession | |
| `15_multicds_assembly_check` | | rows sharing an assembly or nucleotide accession | not part of a standard run |

### 4. Building the databases

| stage | what it does |
|-------|--------------|
| `17_build_protein_database`, `17_build_genome_database` | assemble the tables |
| `18b_refactor_proteins` | sequence-level deduplication, host and date normalisation, stable `mcrdb_id` |
| `18_build_sqlite_db`, `18_build_api_files` | write what the application reads |
| `31_build_contig_cds` | windowed CDS table for the gene maps |

### 5. Gene neighbourhoods

| stage | tool | what it does | parameters |
|-------|------|--------------|------------|
| `23_flankseq_cluster` | MMseqs2 `easy-cluster` | cluster flanking proteins into gene families | `--min-seq-id 0.5 -c 0.8 --cov-mode 0` |
| `37_flankseq_cluster_levels` | MMseqs2 `easy-cluster` | the same at four identity levels | `--min-seq-id 0.6 / 0.7 / 0.8 / 0.9` |
| `23b_group_neighborhoods` | | loci to distinct arrangements, grouped by shared family content | Jaccard 0.5 |
| `24_clinker_groups` | clinker | one comparison figure per group | `CLINKER_TOP_GROUPS` = 150, up to 30 variants per figure |
| `35_clinker_groups_full` | clinker | uncapped figures for groups above 30 variants | |
| `34_flankseq_threshold_sweep` | MMseqs2 | the chain re-run across both thresholds | `--min-seq-id` 0.3 – 0.9, Jaccard 0.3 / 0.5 / 0.7 |
| `36_bigscape` | BiG-SCAPE | independent grouping, as a cross-check | |

Gene families are defined by sequence, not by annotation text.

### 6. Further analyses

| stage | tool | question |
|-------|------|----------|
| `22_vcontact` | vConTACT2 | do the contigs geNomad calls virus correspond to described phage taxa |
| `32_vcontact_plasmids` | vConTACT2 | does mcr ride a phage-plasmid |
| `28_fetch_parse_candidate_cds` | | gene context for candidates with no family call |
| `30_parse_gb_missing_cds` | Biopython | CDS for mcr contigs stage 06 does not read |
| `25_summary` | | recompute every reported number and figure from the databases |
| `29_compress_gb_archive` | | compress the GenBank archive |

Stages `19`–`21` are superseded neighbourhood grouping, kept for provenance and
not part of a run. Stages tagged *coex* handle contigs carrying more than one
mcr gene and are part of the standard run.

## Requirements

SLURM and the following conda environments. Versions are those the published
results were produced with.

| environment | software | version |
|-------------|----------|---------|
| `mgr` | MMseqs2 | 17.b804f |
| | geNomad | 1.11.1 |
| | HMMER | 3.4 |
| | AMRFinderPlus | 4.0.23 |
| | eggNOG-mapper | 2.1.12 |
| | Prodigal | 2.6.3 |
| | BLAST+ | 2.17.0 |
| | Biopython | 1.85 |
| | Python | 3.12.9 |
| `amr_env` | AMRFinderPlus | 4.0.23 |
| `eggnog` | eggNOG-mapper | 2.1.13 |
| `mob` | MOB-suite | 3.1.9 |
| `tncomp` | TnComp_finder | from source |
| `clinkerg` | clinker | 0.0.32 |
| `vcontact2` | vConTACT2 | 0.11.3 |
| `islandpath` | IslandPath-DIMOB | 1.0.6 |

### `.env`

`cp .env.example .env`, then fill in:

| variable | value |
|----------|-------|
| `MGR_ROOT` | project root holding `data/`, `logs/`, `results/`, `tmp/`, `tools/` |
| `NCBI_API_KEY`, `EDIRECT_EMAIL` | NCBI credentials; without a key the fetch stages run at a third of the throughput |
| `CONDA_SH` | `<miniconda>/etc/profile.d/conda.sh` |
| `NR_DB` | NCBI nr as an MMseqs2 database |
| `AMRFINDER_DB`, `METGENEDB_DB`, `MOBSUITE_DB`, `EGGNOG_DB`, `GENOMAD_DB`, `METHMM_DB` | local copies of the reference databases |
| `TNCOMP_FINDER`, `BLAST_BIN` | path to `TnComp_finder.py`, and the BLAST+ `bin/` AMRFinderPlus calls |

`.env` is gitignored and holds a real API key. Never commit it.

## Usage

```bash
cp .env.example .env
sbatch pipeline/01_run_mmseqs.sh
```

Run every stage **from the repository root**: `source config.sh`, the relative
`logs/` paths and `python3 jobs/...` all depend on it. Progress goes to
`logs/<name>_<jobid>.out`, errors to the matching `.err`.

A full run takes days, most of it in the NCBI fetches (02, 03, 05, 26) and the
protein annotation (11). The fetch stages are rate-limited by NCBI, so more CPUs
do not make them faster.

### Resources

Each script carries its own `#SBATCH`. The heaviest:

| stage | CPUs | memory |
|-------|------|--------|
| `01_run_mmseqs` | 40 | 500 GB |
| `06_parse_nuccore_coex`, `07_extract_mcr_flanks` | | 120 GB |
| `09_annotate_contigs_genomad`, `09_annotate_contigs_mobsuite` | 24 | 120 GB |
| `11_annotate_proteins_metgenedb`, `11_annotate_proteins_methmm` | 24 | 120 GB |
| `17_build_*`, `18_build_sqlite_db` | | 120 GB |
| `23_flankseq_cluster`, `37_flankseq_cluster_levels` | 16 | 64 GB |

Stage 01 needs a large-memory node: it holds an MMseqs2 index of nr.

### Checks

Read-only, seconds, non-zero exit on a gap. Run between stages.

```bash
python3 checks/check_stage_outputs.py         # any stage: did it leave its output
python3 checks/check_stage_outputs.py 23 23b  # or named stages
python3 checks/check_ipg_completeness.py      # after stage 03
python3 checks/check_nuccore_completeness.py  # after stage 05
python3 checks/check_parse_consistency.py     # after stage 06
```

The three named checks read contents. `check_stage_outputs.py` covers the rest
shallowly: output exists and clears a size floor no real run falls below.

### Resuming

Fetch stages skip accessions already on disk and can be resubmitted. Sharded
annotation stages (11, 16) work per batch; the batch id is in the log filename.
Database build stages (17, 18, 18b, 31) rewrite their output and can be repeated.

### Changing the neighbourhood window

`FLANK_BP` in `config.sh` is how far either side of an mcr gene counts as its
neighbourhood, at 10 kb. It is read by the flank extraction, the orthologue
clustering and the clinker slices alike, so a locus means the same thing at
every step. Changing it means re-running stage 07 and everything downstream.

### Reproducing the published databases

Run stages 01–37 in order with the versions above. Stage 25 recomputes every
reported number and figure from the finished databases.

## Where things are written

Everything under `$MGR_ROOT/data`, none of it in git.

| path | size | nature |
|------|------|--------|
| `data/assemblies/` | ~214 GB | raw NCBI assemblies |
| `data/results/` | ~146 GB | annotation and alignment outputs |
| `data/nuccore/` | large | fetched GenBank records (`gb/`, `gb_coex/`) |
| `data/mmseqs/` | ~1.6 GB | MMseqs2 indexes and search results |
| `data/ipg/` | <0.1 GB | IPG raw and deduplicated tables |

Per stage:

| stage | writes |
|-------|--------|
| `01` | `data/mmseqs/raw/` search results against nr |
| `03`, `04` | `data/ipg/` raw and deduplicated IPG tables |
| `05` | `data/nuccore/gb_coex/` GenBank per contig, ~288 GB before compression |
| `07` | `data/results/flanks/` region around each mcr gene |
| `09` | `data/results/genomad/`, `mobsuite/`, `tncomp/` |
| `11`, `16` | `data/results/amrfinder/`, `metgenedb/`, `methmm/`, `eggnog/` |
| `13` | `data/results/AllVs116/mmseqsAllVs116_2.m8` |
| `23`, `37` | `data/results/neighborhoods/flankseq/` proteins, metadata, clustering at five levels |
| `23b` | `neighborhood_group_map.tsv`, `neighborhood_variant_map.tsv`, `neighborhood_group_reps.tsv` |
| `24`, `35` | `data/results/clinker_groups/`, `clinker_groups_full/` |
| `27` | `data/results/islands/` |
| `34` | the grouping recomputed across both thresholds |
| `25` | the reported numbers and figures |

The geNomad tree carries more than the per-contig class:
`summary/*_virus_summary.tsv` has `topology` and `coordinates`, saying whether a
call covers the whole sequence or a region;
`find_proviruses/*_provirus.tsv` gives that region as `source_seq`, `start`,
`end`, with `integrases` and `in_seq_edge`.

Only the final SQLite databases are worth backing up. The inputs are
re-downloadable.

## Curation between pipeline and application

The databases as they leave stage 25 are not what the application serves. The
scripts under `curation/` in the application repository complete the mcr loci the
annotation join missed, rebuild the CDS table, load island calls and the
neighbourhood grouping, derive genus and species, attach the four clustering
levels, and remove the threefold duplication in the TnComp results. That
repository documents their order.

## Deduplication

A duplicate is the same biological observation recorded twice: RefSeq/INSDC
double bookkeeping, or IPG expansion. The same gene in a different isolate is a
clone and is kept.

Two layers:

1. **IPG layer** — `jobs/dedup_ipg.py`, stage 04. Within one `asm_core` (the
   numeric core shared by a `GCF_`/`GCA_` pair): where the same locus
   (`start`, `stop`, `strand`) exists as both RefSeq and GenBank, keep RefSeq;
   collapse the same locus repeated across WGS contigs of one assembly to one
   row. A GenBank row is dropped only when its RefSeq twin is in the same group.
   A different `asm_core` is never collapsed. Rows with no assembly pass through.

2. **Sequence layer** — `jobs/refactor_transform.py`, stage 18b, authoritative.
   One canonical row per protein sequence and nucleotide core, preferring RefSeq
   genomic, then INSDC, then RefSeqGene. Collapsed accessions are kept as a JSON
   cross-reference.

## Repository layout

```
config.sh        paths and credentials; every stage sources it
.env.example     copy to .env (gitignored) and fill in
pipeline/        numbered SLURM stage scripts, run from the repository root
jobs/            the Python the stages call
checks/          read-only completeness checks
docs/            pipeline figure, threshold sweep table
archive/         superseded scripts, kept for provenance
utils/           helpers and figure scripts
```

## Citing

`CITATIONS.md` lists every tool with its version and primary publication. Cite
the tools as well as this work.

## Licence

Code: MIT, see `LICENSE`. The data it produces is not covered by that — it
derives from NCBI (nr, RefSeq, GenBank, Identical Protein Groups, BioSample) and
from the reference databases above, each carrying its own terms.
