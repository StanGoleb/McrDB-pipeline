# McrDB pipeline

A reproducible pipeline that builds the databases behind **MCRDB**, a catalogue of
mobile colistin resistance (*mcr*) genes and their genomic context.

Starting from the MCR reference prototypes, it searches NCBI for homologues,
recovers the genome each homologue sits in, annotates the contig and the genes
around it with a panel of tools, reduces the result to one row per real
biological observation, and writes the SQLite databases the web application
serves.

The web application lives in a separate repository (McrDB-app). The thesis
write-up is kept with the thesis, not here.

## What it produces

| file | contents |
|------|----------|
| `proteins.sqlite` | one row per deduplicated mcr protein record, with its family and subfamily call, closest reference, host taxonomy, geography and collection date |
| `genomes.sqlite` | contigs, assemblies, annotation hits, the windowed CDS table the gene maps are drawn from, neighbourhood groups and their variants, genomic islands |
| `mmseqs_index.sqlite` | every alignment of every record against the reference prototypes, for the identity and coverage filters |
| `clinker_groups/` | one interactive locus comparison figure per neighbourhood group |

`DATA.md` records where these sit, how large the intermediates are, and which
external reference databases you must supply.

## Pipeline summary

![The pipeline as a directed graph](docs/figures/fig27_pipeline.png)

Stages are nodes, the data passing between them are edges, and the phases below
are the clusters. Regenerate it with `python3 utils/make_pipeline_figure.py
docs/figures` after adding or moving a stage.

Stages are numbered and run from the repository root. Each is a SLURM batch
script that sources `config.sh`, activates its conda environment, and calls the
Python in `jobs/`. The number is the order, not a dependency graph: the phases
below are sequential, and stages inside a phase are independent unless stated.

### 1. Collecting the records

| stage | tool | what it does | key parameters |
|-------|------|--------------|----------------|
| `01_run_mmseqs` | MMseqs2 | search the MCR reference prototypes against NCBI nr | sensitivity `-s 7.5`, `--min-seq-id 0.4`, `-c 0.7` in coverage mode 1 |
| `02_fetch_proteins` | NCBI eutils | pull the sequence of every hit | |
| `03_fetch_ipg` | NCBI eutils | pull each protein's Identical Protein Group, which links one protein to every genome carrying it | |
| `04_dedup_ipg` | | collapse coordinate redundancy inside one assembly | conservative; see Deduplication below |
| `05_fetch_nuccore_coex` | NCBI eutils | fetch the GenBank record of every carrying contig | |
| `06_parse_nuccore_coex` | Biopython | parse contig metadata and CDS out of those records | |
| `07_extract_mcr_flanks` | | cut the region around each mcr gene | `FLANK_BP`, 10 kb either side |
| `08_annotate_nuccore_meta` | | normalise contig and source metadata | |
| `26_fetch_biosample` | NCBI eutils | add the BioSample attributes: host, isolation source, geography, collection date | |

The search threshold at stage 01 is deliberately permissive. It defines the
candidate set; the family call is made later, at stage 14, against the reference
prototypes rather than against nr.

### 2. Annotating the genomic context

| stage | tool | what it does | key parameters |
|-------|------|--------------|----------------|
| `09_annotate_contigs_genomad` | geNomad | chromosome, plasmid or virus per contig | `end-to-end`, 24 threads |
| `09_annotate_contigs_mobsuite` | MOB-suite | replicon type, relaxase, mate-pair formation system | |
| `09_annotate_contigs_tncomp` | TnComp_finder | transposons and insertion sequences | |
| `10_extract_proteins_from_gb_coex`, `10_split_proteins_coex` | | shard the CDS proteins into batches of 10,000 | |
| `11_annotate_proteins_amrfinder` | AMRFinderPlus | resistance genes | protein mode `-p` |
| `11_annotate_proteins_metgenedb` | MMseqs2 | metal resistance genes, by search against MetGeneDB | |
| `11_annotate_proteins_methmm` | HMMER `hmmsearch` | metal resistance profiles | `-E 1e-5` |
| `11_annotate_proteins_eggnog` | eggNOG-mapper | orthology and functional categories | |
| `16_annotate_coex_*` | | repeat AMRFinderPlus, MetGeneDB and MetHMM over the co-occurring contigs of the same assemblies | identical thresholds to stage 11 |
| `27_annotate_islands_dimob` | IslandPath-DIMOB | genomic islands on chromosomal contigs | |
| `33_parse_eggnog` | | reduce the eggNOG output to the joinable fields | |

### 3. Classifying each record

| stage | tool | what it does | key parameters |
|-------|------|--------------|----------------|
| `12_extract_dedup_seqs` | | collect the distinct sequences | |
| `13_AllVs116_mmseqs2` | MMseqs2 | align every distinct sequence against all 116 reference prototypes | `--alignment-mode 3`, global alignment |
| `14_add_closest_ref_mmseqs` | | turn those alignments into the closest-reference call each record carries | |
| `14_annotate_ipg_dbsource` | | tag the database each accession came from | |
| `15_multicds_assembly_check` | | list rows sharing an assembly or nucleotide accession, for inspection by hand | not part of a standard run |

Stage 13 uses a global alignment because the question is which prototype a
sequence *is*, not which region of it matches. A local alignment would let a
conserved domain carry a call the whole protein does not support.

### 4. Building the databases

| stage | what it does |
|-------|--------------|
| `17_build_protein_database`, `17_build_genome_database` | assemble the tables |
| `18b_refactor_proteins` | sequence-level deduplication, host and date normalisation, stable `mcrdb_id` |
| `18_build_sqlite_db`, `18_build_api_files` | write what the application reads |
| `31_build_contig_cds` | build the windowed CDS table the gene maps are drawn from |

### 5. Gene neighbourhoods

| stage | tool | what it does | key parameters |
|-------|------|--------------|----------------|
| `23_flankseq_cluster` | MMseqs2 `easy-cluster` | cluster the flanking proteins into gene families by sequence | `--min-seq-id 0.5 -c 0.8 --cov-mode 0` |
| `37_flankseq_cluster_levels` | MMseqs2 `easy-cluster` | the same clustering at four identity levels, so the viewer can choose how similar two genes must be to be drawn as one | `--min-seq-id 0.6 / 0.7 / 0.8 / 0.9`, `-c 0.8 --cov-mode 0` |
| `23b_group_neighborhoods` | | reduce loci to distinct arrangements and group them by shared family content | |
| `24_clinker_groups` | clinker | one comparison figure per group | up to 30 variants per figure |
| `35_clinker_groups_full` | clinker | uncapped figures for the twenty groups stage 24 truncates | |
| `34_flankseq_threshold_sweep` | MMseqs2 | re-run the chain across a range of both thresholds, so neither is taken on trust | `--min-seq-id` 0.3 to 0.9 |
| `36_bigscape` | BiG-SCAPE | cross-check the grouping against an independent method | |

Gene families here are defined by sequence, not by annotation text. Two genes
described as "IS26 transposase" and "transposase IS26" are the same family only
if their sequences say so.

### 6. Further analyses

| stage | tool | question it answers |
|-------|------|---------------------|
| `22_vcontact` | vConTACT2 | do the contigs geNomad calls virus correspond to described phage taxa |
| `32_vcontact_plasmids` | vConTACT2 | does mcr ever ride a phage-plasmid, which the virus-only run would never look at |
| `28_fetch_parse_candidate_cds` | | gene context for the candidates that carry no family call |
| `30_parse_gb_missing_cds` | Biopython | CDS for the mcr contigs stage 06 does not read |
| `25_summary` | | recompute every reported number and figure from the databases |
| `29_compress_gb_archive` | | keep the GenBank archive compressed |

Stages `19`, `20` and `21` are earlier passes at neighbourhood grouping, kept for
provenance and not part of a run.

**The coex branch.** Stages tagged *coex* handle contigs carrying more than one
*mcr* gene. It is part of the standard run, not an option.

## Quick start

```bash
git clone https://github.com/StanGoleb/McrDB-pipeline.git
cd McrDB-pipeline
cp .env.example .env          # then edit MGR_ROOT, NCBI_API_KEY, EDIRECT_EMAIL, the *_DB paths and CONDA_SH
sbatch pipeline/01_run_mmseqs.sh
```

Run every stage **from the repository root**, so that `source config.sh`, the
relative `logs/` paths and `python3 jobs/...` all resolve.

`docs/usage.md` covers running a stage, the resources each one asks for, and how
to resume a partial run. `docs/output.md` says what each stage writes and where.
`CITATIONS.md` lists every tool with its version and publication, `DATA.md` the
data layout and the external databases, and `CHANGELOG.md` what has changed and
when.

## Requirements

SLURM, and conda environments holding the following. Versions are those the
published results were produced with.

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

External reference databases (nr, AMRFinderPlus, MetGeneDB, MOB-suite, eggNOG,
geNomad, MetHMM) are not produced here and are referenced through `*_DB`
variables in `.env`. `DATA.md` lists them and what to download.

## Repository layout

```
config.sh        single source of paths and credentials; every stage sources it
.env.example     copy to .env (gitignored) and fill in
pipeline/        numbered SLURM stage scripts, run from the repository root
jobs/            the Python the stages call
checks/          fast read-only completeness checks, run between stages
docs/            usage and output documentation
archive/         superseded and exploratory scripts, kept for provenance
utils/           one-off helpers and figure scripts
```

Data is not in git. See `DATA.md`.

## One window for the whole pipeline

How far either side of an mcr gene counts as its neighbourhood is a single
value, `FLANK_BP` in `config.sh`, set to 10 kb. The flank extraction, the
orthologue clustering and the clinker slices all read it, so a locus means the
same thing at every step. Ten kilobases comfortably contains the composite
transposon that carries mcr-1 (ISApl1-mcr-1-pap2-ISApl1, about 2.6 kb) together
with the context around it, and gives a median of nine flanking genes per locus.

## Deduplication

A *duplicate* is the same biological observation recorded more than once, which
in practice means NCBI's RefSeq and INSDC double bookkeeping, or IPG expansion.
The same gene in a **different isolate** is a *clone* and is kept. The
distinction matters: collapsing clones would understate how widespread a gene
is, and keeping duplicates would overstate it.

Two layers, in order:

1. **IPG layer**, `jobs/dedup_ipg.py` at stage 04, conservative. Within one
   physical assembly (`asm_core`, the numeric core shared by a `GCF_`/`GCA_`
   pair): where the same locus exists as both RefSeq and GenBank, keep RefSeq;
   collapse the same locus repeated across the WGS contigs of one assembly to a
   single row. A GenBank row is dropped only when its RefSeq twin is present, so
   no gene is ever lost. A different `asm_core` is a different isolate and is
   never collapsed. Rows with no assembly pass through untouched.

2. **Sequence layer**, `jobs/refactor_transform.py` at stage 18b, authoritative.
   Collapses to one canonical row per protein sequence and nucleotide core,
   preferring RefSeq genomic, then INSDC, then RefSeqGene. Every collapsed
   accession is preserved as a JSON cross-reference, so nothing is discarded.

## Checks

The scripts in `checks/` are fast, read-only, and exit non-zero on a gap, so a
run stops at the stage that broke rather than needing a repair pass later. Run
each one directly after its stage.

## Citing

`CITATIONS.md` lists every tool with its version and primary publication. If you
use the databases this pipeline produces, please cite the tools as well as this
work.

## Licence

The code in this repository is under the MIT licence; see `LICENSE`.

The data it produces is not covered by that. It derives from NCBI (nr, RefSeq,
GenBank, Identical Protein Groups, BioSample) and from the reference databases
listed in `DATA.md`, each of which carries its own terms. Cite the tools as
`CITATIONS.md` sets out.
