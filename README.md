# McrDB pipeline

Builds the databases behind **MCRDB**, a catalogue of mobile colistin resistance
(*mcr*) genes and their genomic context. An MMseqs2 search of the mcr reference
proteins against NCBI nr defines the candidate set, which therefore includes
homologues their depositor never called mcr. Every candidate is traced through
its Identical Protein Group to the genomes that carry it, those records are
fetched and annotated, the family call is made against the reference proteins,
and the result is written to SQLite.

The web application is a separate repository (McrDB-app).

*Polish version: [README.pl.md](README.pl.md).*

## Pipeline

![The pipeline as a directed graph](docs/figures/fig27_pipeline.png)

Stages are numbered SLURM scripts. Each one reads `config.sh` for paths and
credentials, activates the conda environment and calls Python in `jobs/`. The
number is the order; stages within a phase are independent unless an input says
otherwise, and a stage stops immediately if an input it needs is not there.
Regenerate the figure with `python3 utils/make_pipeline_figure.py docs/figures`.

Paths in the tables are relative to the data directory.

The command column names what actually computes: the tool and the settings that matter. Where a stage only runs code from this repository, the script is the command; where it drives a tool, the wrapper is in brackets after it.

### 1. Collecting the records

| stage | command | in | out |
|-------|---------|----|-----|
| `01_search_nr` | `mmseqs search … -s 7.5 --min-seq-id 0.5 -c 0.6` | the mcr reference proteins, nr | `mmseqs/raw/mcr_vs_nr.m8` |
| `02_fetch_proteins` | `efetch db=protein rettype=fasta` (`jobs/fetch_proteins.py`) | `mmseqs/raw/mcr_vs_nr.m8` | `mmseqs/processed/mmseqs_targets.faa` |
| `03_fetch_ipg` | `efetch db=ipg retmode=xml` (`jobs/fetch_ipg.py`) | `mmseqs/processed/mmseqs_targets.faa` | `ipg/raw/ipg_full.parquet` |
| `04_dedup` | `jobs/dedup.py` | `ipg/raw/ipg_full.parquet` | `ipg/dedup/ipg_dedup.parquet` |
| `05_fetch_nuccore` | `datasets summary genome accession --report sequence`, then `efetch db=nuccore rettype=gbwithparts` (`jobs/fetch_nuccore.py`) | `ipg/dedup/ipg_dedup.parquet` | `nuccore/gb/`, `nuccore/gb_coex/` |
| `06_parse_nuccore` | `Bio.SeqIO.parse(…, "genbank")` (`jobs/parse_nuccore.py`) | `nuccore/gb/`, `nuccore/gb_coex/` | `assemblies/parsed/`: contig metadata, CDS table, CDS translations, contig sequences |
| `07_extract_mcr_flanks` | `jobs/extract_mcr_flanks.py` | `assemblies/parsed/cds_features.parquet` | `assemblies/parsed/cds_features_annotated.parquet`, `results/flanks/` |
| `08_annotate_nuccore_meta` | `jobs/annotate_nuccore_meta.py` | `assemblies/parsed/nuccore_meta.parquet` | `nuccore/meta/nuccore_meta_annotated.parquet` |
| `09_fetch_biosample` | `datasets summary genome accession --as-json-lines` (`jobs/fetch_biosample.sh`) | the assembly accessions | `results/biosample/` |

Stage 05 fetches two sets: the contigs that carry a candidate, and the other
contigs of the assemblies those sit in. The second set is what makes it possible
to ask whether a gene found beside mcr also occurs elsewhere in the same genome.
Both are parsed by stage 06, which calls a contig an mcr contig when the
deduplicated set puts an mcr gene on it.

### 2. Annotating the genomic context

| stage | command | in | out |
|-------|---------|----|-----|
| `10_annotate_contigs_genomad` | `genomad end-to-end` | `assemblies/parsed/nuccore_contigs.fna` | `results/genomad/` |
| `11_annotate_contigs_mobsuite` | `mob_recon` | `assemblies/parsed/nuccore_contigs.fna` | `results/mobsuite/` |
| `12_annotate_contigs_tncomp` | `TnComp_finder.py -i 90 -c 95` | `assemblies/parsed/nuccore_contigs.fna` | `results/tncomp/` |
| `13_split_proteins` | `jobs/split_proteins.py` | `assemblies/parsed/nuccore_proteins.faa` | `assemblies/split_10k/` |
| `14_annotate_proteins_amrfinder` | `amrfinder -p` | `assemblies/split_10k/` | `results/amrfinder/` |
| `15_annotate_proteins_metgenedb` | `mmseqs easy-search … --min-seq-id 0.4 -c 0.7 -e 1e-5` | `assemblies/parsed/nuccore_proteins.faa` | `results/metgenedb/proteins_vs_metgenedb.m8` |
| `16_annotate_proteins_methmm` | `hmmsearch -E 1e-5` | `assemblies/split_10k/` | `results/methmm/` |
| `17_annotate_proteins_eggnog` | `emapper.py -m diamond` | `assemblies/parsed/nuccore_proteins.faa` | `results/eggnog/nuccore_proteins.emapper.annotations` |
| `18_parse_eggnog` | `jobs/parse_eggnog.py` | `results/eggnog/nuccore_proteins.emapper.annotations` | `results/eggnog/eggnog_function.tsv` |
| `19_annotate_islands_dimob` | `islandpath` (`jobs/annotate_islands_dimob.py`) | `assemblies/parsed/cds_features_annotated.parquet` | `results/islands/` |

geNomad, MOB-suite and TnComp_finder read the contigs that carry mcr. The
protein annotations cover every CDS of every fetched record, mcr contigs and the
other contigs of their assemblies alike.

Islands are called on the mcr contigs geNomad assigns to chromosome.
IslandPath-DIMOB is one of the four methods IslandViewer integrates and the only
one that applies here: the other three need a closed genome, or close relatives
to compare against.

### 3. Classifying each record

| stage | command | in | out |
|-------|---------|----|-----|
| `20_extract_dedup_seqs` | `jobs/extract_dedup_seqs.py` | `ipg/dedup/ipg_dedup.parquet`, `assemblies/parsed/nuccore_proteins.faa` | `results/AllVs116/filtered_proteins.fasta` |
| `21_search_reference` | `mmseqs search -s 9.5 --alignment-mode 3 -c 0.5` | `results/AllVs116/filtered_proteins.fasta`, the mcr reference proteins | `results/AllVs116/mmseqsAllVs116_2.m8` |
| `22_add_closest_ref` | `jobs/add_closest_ref_mmseqs.py` | `results/AllVs116/mmseqsAllVs116_2.m8`, `ipg/dedup/ipg_dedup.parquet` | `ipg/meta/ipg_dedup_closest_ref.csv` |

The alignment is global: the question is which reference a sequence is, not
which region of it matches, and a local alignment would let a conserved domain
carry a call the whole protein does not support.

### 4. Building the databases

| stage | command | in | out |
|-------|---------|----|-----|
| `23_build_protein_table` | `jobs/build_protein_database.py` | `ipg/meta/ipg_dedup_closest_ref.csv` | `results/extracted_metadata/proteins_v2.parquet` |
| `24_build_proteins_sqlite` | `jobs/build_sqlite_db.py` | `results/extracted_metadata/proteins_v2.parquet`, `results/AllVs116/mmseqsAllVs116_2.m8` | `proteins_v2.sqlite`, `mmseqs_index.sqlite` |
| `25_normalise_proteins` | `jobs/refactor_transform.py` | `results/extracted_metadata/proteins_v2.sqlite` | `results/extracted_metadata/proteins_refactored.sqlite` |
| `26_build_genome_database` | `jobs/build_genome_database.py` | the normalised proteins, contig metadata, every annotation output | `results/genomes/genomes_v5.sqlite` |
| `27_build_contig_cds` | `jobs/contig_cds.py` | `assemblies/parsed/cds_features_annotated.parquet` | `results/neighborhoods/contig_cds.tsv` |

Stage 25 normalises host and collection date, mints the stable `mcrdb_id` and
prefixes the columns by where a value comes from: `src_` for what the deposit
says, `mcrdb_` for what this work derives. Stage 27 writes the CDS the
application draws, which is a wider window than the one the neighbourhood
analysis measures.

### 5. Gene neighbourhoods

| stage | command | in | out |
|-------|---------|----|-----|
| `28_cluster_flank_proteins` | `mmseqs easy-cluster -c 0.8 --cov-mode 0` at identity 0.5, 0.6, 0.7, 0.8 and 0.9 (`jobs/flank_proteins_from_gb.py`) | `ipg/dedup/ipg_dedup.parquet`, `nuccore/gb/` | `results/neighborhoods/flankseq/` |
| `29_group_neighborhoods` | `jobs/group_neighborhoods.py` | `results/neighborhoods/flankseq/` | `neighborhood_group_map.tsv`, `neighborhood_variant_map.tsv`, `neighborhood_group_reps.tsv` |
| `30_clinker_groups` | `clinker` (`jobs/make_group_clinker.py`) | `neighborhood_variant_map.tsv`, the CDS table | `results/clinker_groups/` |
| `31_threshold_sweep` | `mmseqs easy-cluster` at identity 0.3–0.9 × Jaccard 0.3, 0.5, 0.7 | `results/neighborhoods/flankseq/flank_proteins.faa` | `results/neighborhoods/sweep/sweep.tsv` |
| `32_bigscape` | `bigscape cluster --mix --no-classify` | `results/clinker_groups/` | `results/bigscape/out/` |

`FLANK_BP` in `config.sh` is how far either side of an mcr gene counts as its
neighbourhood. Stage 28 clusters the flanking proteins into gene families at
five identity levels, 0.5 being the one the grouping uses; stage 29 reduces each
locus to the set of families around it, collapses identical sets into
arrangements and groups arrangements that share at least `NEIGHBOURHOOD_JACCARD`
of their content. Stage 30 takes `CLINKER_MODE=top` for a readable figure per
group, `full` for every variant of the largest groups, and `CLINKER_REDRAW=1` to
redraw from slices already cut.

### 6. Further analyses

| stage | command | in | out |
|-------|---------|----|-----|
| `33_vcontact` | `vcontact2 --rel-mode Diamond --pcs-mode MCL --vcs-mode ClusterONE` (`jobs/vcontact_prep.py --target`) | `results/genomad/`, `ipg/dedup/ipg_dedup.parquet` | `results/vcontact_virus/out/`, `results/vcontact_plasmid/out/` |
| `34_compress_gb_archive` | `gzip` | `nuccore/` | the same tree compressed |

`VCONTACT_TARGET=virus` places the contigs geNomad assigns to virus against the
reference phage set. `VCONTACT_TARGET=plasmid` asks the same of the mcr plasmids
of at least `PLASMID_MIN_BP`: geNomad has no phage-plasmid class and assigns such
a replicon to plasmid, so a plasmid that shares protein content with described
phages is a phage-plasmid candidate. That run is dereplicated first, because the
large mcr replicons are near-identical across isolates.

## Deduplication

A duplicate is the same biological observation recorded twice. The same gene in
a different isolate is a clone and is kept. Stage 04 applies three rules, in
this order, and reports what each removed:

1. **The same locus on the twin records of one sequence.** NCBI issues a genome
   both an INSDC and a RefSeq accession, so the locus appears twice at identical
   coordinates. Rows are grouped on the nucleotide core — the accession without
   its RefSeq prefix and version — together with start, stop and strand, and the
   RefSeq row survives.
2. **The same locus repeated across the contigs of one assembly.** A locus that
   falls on several WGS contigs of one assembly is one observation. Rows are
   grouped on assembly, start, stop and strand.
3. **RefSeqGene.** An `NG_` record is a curated reference copy of a gene, not an
   isolate, and is dropped when the same protein is also on a genomic record.

What none of them catch: a complete replicon whose RefSeq copy was renamed
rather than prefixed (`CP…` against `NC…`). The two accession cores differ, the
coordinates differ, and nothing in the record links them.

Every accession folded into a surviving row is kept on it as a cross-reference,
so nothing is lost, only collapsed.

## Running it

```bash
conda env create -f environment.yml
cp .env.example .env          # paths, NCBI credentials, reference databases
sbatch pipeline/01_search_nr.sh
```

`environment.yml` is the one environment every stage uses; `.env` is gitignored
and holds a real API key, so never commit it. Progress goes to
`logs/<name>_<jobid>.out` and errors to the matching `.err`.

## Citing

`CITATIONS.md` lists every tool with its version and primary publication. Cite
the tools as well as this work.

## Licence

Code: MIT, see `LICENSE`. The data it produces is not covered by that — it
derives from NCBI (nr, RefSeq, GenBank, Identical Protein Groups, BioSample) and
from the reference databases above, each carrying its own terms.
