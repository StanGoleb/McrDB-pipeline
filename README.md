# McrDB pipeline

Builds the databases behind **MCRDB**, a catalogue of mobile colistin resistance
(*mcr*) genes and their genomic context. An MMseqs2 search of the mcr reference
proteins against NCBI nr defines the candidate set, which therefore includes
homologues their depositor never called mcr. Every candidate is traced through
its Identical Protein Group to the genomes that carry it, those records are
fetched and annotated, the family call is made against the reference proteins,
and the result is written to SQLite.

The web application is a separate repository (McrDB-app).

## Pipeline

Stages are numbered SLURM scripts. Each one reads `config.sh`, activates the
conda environment and calls Python in `jobs/`. The number is the order, and a
stage stops immediately if an input it needs is not there.

The command column names what actually computes: the tool and the settings that
matter. Where a stage only runs code from this repository, the script is the
command; where it drives a tool, the wrapper is in brackets after it.

### 1. Collecting the records

| stage | command | in | out |
|-------|---------|----|-----|
| `01_search_nr` | `mmseqs search … -s 7.5 --min-seq-id 0.6 -c 0.9` | the mcr reference proteins, nr | `mmseqs/raw/mcr_vs_nr.m8` |
| `02_fetch_proteins` | `efetch db=protein rettype=fasta` (`jobs/fetch_proteins.py`) | `mmseqs/raw/mcr_vs_nr.m8` | `mmseqs/processed/mmseqs_targets.faa` |
| `03_fetch_ipg` | `efetch db=ipg retmode=xml` (`jobs/fetch_ipg.py`) | `mmseqs/processed/mmseqs_targets.faa` | `ipg/raw/ipg_full.parquet` |
| `04_dedup` | `jobs/dedup.py` | `ipg/raw/ipg_full.parquet` | `ipg/dedup/ipg_dedup.parquet` |
| `05_fetch_nuccore` | `datasets summary genome accession --report sequence`, then `efetch db=nuccore rettype=gbwithparts` (`jobs/fetch_nuccore.py`) | `ipg/dedup/ipg_dedup.parquet` | `nuccore/gb/`, `nuccore/gb_coex/` |
| `06_parse_nuccore` | `Bio.SeqIO.parse(…, "genbank")` (`jobs/parse_nuccore.py`) | `nuccore/gb/`, `nuccore/gb_coex/`, `nuccore/gb_patch/` | `assemblies/parsed/`: contig metadata with the source feature, taxid and lineage, CDS table, CDS translations, contig sequences |
| `07_extract_mcr_flanks` | `jobs/extract_mcr_flanks.py` | `assemblies/parsed/cds_features.parquet` | `assemblies/parsed/cds_features_annotated.parquet`, `results/flanks/` |
| `08_fetch_biosample` | `datasets summary genome accession --as-json-lines` (`jobs/fetch_biosample.sh`) | the assembly accessions | `results/biosample/` |

Stage 05 fetches two sets: the contigs that carry a candidate, and the other
contigs of the assemblies those sit in. Both are parsed by stage 06, which
calls a contig an mcr contig when the deduplicated set puts an mcr gene on it.

### 2. Annotating the genomic context

| stage | command | in | out |
|-------|---------|----|-----|
| `09_annotate_contigs_genomad` | `genomad end-to-end` | `assemblies/parsed/nuccore_contigs.fna` | `results/genomad/` |
| `10_annotate_contigs_mobsuite` | `mob_recon` | `assemblies/parsed/nuccore_contigs.fna` | `results/mobsuite/` |
| `11_annotate_contigs_tncomp` | `TnComp_finder.py -i 90 -c 95` | `assemblies/parsed/nuccore_contigs.fna` | `results/tncomp/` |
| `12_split_proteins` | `jobs/split_proteins.py` | `assemblies/parsed/nuccore_proteins.faa` | `assemblies/split_10k/` |
| `13_annotate_proteins_amrfinder` | `amrfinder -p` | `assemblies/split_10k/` | `results/amrfinder/` |
| `14_annotate_proteins_metgenedb` | `mmseqs easy-search … --min-seq-id 0.4 -c 0.7 -e 1e-5` | `assemblies/parsed/nuccore_proteins.faa` | `results/metgenedb/proteins_vs_metgenedb.m8` |
| `15_annotate_proteins_methmm` | `hmmsearch -E 1e-5` | `assemblies/split_10k/` | `results/methmm/` |
| `16_annotate_proteins_eggnog` | `emapper.py -m diamond` | `assemblies/parsed/nuccore_proteins.faa` | `results/eggnog/nuccore_proteins.emapper.annotations` |
| `17_parse_eggnog` | `jobs/parse_eggnog.py` | `results/eggnog/nuccore_proteins.emapper.annotations` | `results/eggnog/eggnog_function.tsv` |
| `18_annotate_islands_dimob` | `islandpath` (`jobs/annotate_islands_dimob.py`) | `assemblies/parsed/cds_features_annotated.parquet` | `results/islands/` |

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
| `19_extract_dedup_seqs` | `jobs/extract_dedup_seqs.py` | `ipg/dedup/ipg_dedup.parquet`, `assemblies/parsed/nuccore_proteins.faa` | `results/AllVs116/filtered_proteins.fasta` |
| `20_search_reference` | `mmseqs search -s 9.5 --alignment-mode 3 -c 0.5` | `results/AllVs116/filtered_proteins.fasta`, the mcr reference proteins | `results/AllVs116/mmseqsAllVs116_2.m8` |
| `21_add_closest_ref` | `jobs/add_closest_ref_mmseqs.py` | `results/AllVs116/mmseqsAllVs116_2.m8`, `ipg/dedup/ipg_dedup.parquet` | `ipg/meta/ipg_dedup_closest_ref.csv` |

### 4. Building the databases

| stage | command | in | out |
|-------|---------|----|-----|
| `22_build_protein_table` | `jobs/build_protein_database.py` | `ipg/meta/ipg_dedup_closest_ref.csv`, `assemblies/parsed/nuccore_meta.parquet` | `results/extracted_metadata/proteins_v2.parquet` |
| `23_build_proteins_sqlite` | `jobs/build_sqlite_db.py` | `results/extracted_metadata/proteins_v2.parquet`, `results/AllVs116/mmseqsAllVs116_2.m8` | `proteins_v2.sqlite`, `mmseqs_index.sqlite` |
| `24_normalise_proteins` | `jobs/refactor_transform.py` | `results/extracted_metadata/proteins_v2.sqlite` | `results/extracted_metadata/proteins_refactored.sqlite` |
| `25_build_genome_database` | `jobs/build_genome_database.py` | the normalised proteins, contig metadata, every annotation output | `results/genomes/genomes_v5.sqlite` |
| `26_build_contig_cds` | `jobs/contig_cds.py` | `assemblies/parsed/cds_features_annotated.parquet` | `results/neighborhoods/contig_cds.tsv` |

Stage 25 normalises host and collection date, mints the stable `mcrdb_id` and
prefixes the columns by where a value comes from: `src_` for what the deposit
says, `mcrdb_` for what this work derives.

### 5. Gene neighbourhoods

| stage | command | in | out |
|-------|---------|----|-----|
| `27_cluster_flank_proteins` | `mmseqs easy-cluster -c 0.8 --cov-mode 0` at identity 0.5, 0.6, 0.7, 0.8 and 0.9 (`jobs/flank_proteins_from_gb.py`) | `ipg/dedup/ipg_dedup.parquet`, `nuccore/gb/` | `results/neighborhoods/flankseq/` |
| `28_group_neighborhoods` | `jobs/group_neighborhoods.py` | `results/neighborhoods/flankseq/`, `proteins_refactored.sqlite` | `neighborhood_group_map.tsv`, `neighborhood_variant_map.tsv`, `neighborhood_group_reps.tsv` |
| `29_clinker_groups` | `clinker` (`jobs/make_group_clinker.py`) | `neighborhood_variant_map.tsv`, the CDS table | `results/clinker_groups/` |
| `30_threshold_sweep` | `mmseqs easy-cluster` at identity 0.3-0.9 × Jaccard 0.3, 0.5, 0.7 | `results/neighborhoods/flankseq/flank_proteins.faa`, `proteins_refactored.sqlite` | `results/neighborhoods/sweep/sweep.tsv` |
| `31_bigscape` | `bigscape cluster --mix --no-classify` | `results/clinker_groups/` | `results/bigscape/out/` |

`FLANK_BP` in `config.sh` is how far either side of an mcr gene counts as its
neighbourhood. Stage 28 clusters the flanking proteins into gene families at
five identity levels, 0.5 being the one the grouping uses; stage 28 reduces each
locus to the set of families around it, collapses identical sets into
arrangements and groups arrangements that share at least `NEIGHBOURHOOD_JACCARD`
of their content.

### 6. Further analyses

| stage | command | in | out |
|-------|---------|----|-----|
| `32_vcontact` | `vcontact2 --rel-mode Diamond --pcs-mode MCL --vcs-mode ClusterONE` (`jobs/vcontact_prep.py --target`) | `results/genomad/`, `ipg/dedup/ipg_dedup.parquet` | `results/vcontact_virus/out/`, `results/vcontact_plasmid/out/` |
| `33_compress_gb_archive` | `gzip` | `nuccore/` | the same tree compressed |
| `34_family_thresholds` | `jobs/family_thresholds.py --statistic min` | `extracted_metadata/proteins_refactored.sqlite`, the reference homology matrix | `extracted_metadata/family_thresholds.json` |
| `35_cluster_candidates` | `mmseqs easy-cluster --min-seq-id 0.8 -c 0.8`, then `mmseqs easy-search --exhaustive-search 1 -e 1000 --alignment-mode 3` over the references and the cluster representatives (`jobs/cluster_candidates.py`) | `extracted_metadata/proteins_refactored.sqlite`, `family_thresholds.json`, `$MCR_REFERENCE_116` | `results/candidates/candidate_clusters.tsv`, `results/candidates/ssn_nodes.tsv`, `ssn_ava.m8` |
| `36_ava_unique_proteins` | `mmseqs easy-search -s 7.5 --min-seq-id 0.2 -c 0.5` (`jobs/ava_unique_proteins.py`) | `extracted_metadata/proteins_refactored.sqlite` | `extracted_metadata/unique_ava.m8` |
| `37_island_enrichment` | `jobs/island_enrichment.py --min-length 1000000` | `results/islands/`, `proteins_refactored.sqlite`, `genomes_v5.sqlite`, `family_thresholds.json` | `results/islands/enrichment/island_strata.tsv`, `island_families.tsv` |

### Repeating stage 35

Set cover is greedy, so the clusters of candidates depend on the order the
sequences reach it. MMseqs2 shuffles its input database by default and returns
prefilter results in the order the threads finish, which left the small clusters
different between two runs on the same data. Stage 35 therefore takes its
sequences in identifier order, turns the shuffle off, sorts the alignment
results and sorts the two tables it writes. On this dataset the cluster table,
the network nodes and the network edges then come out byte for byte the same at
3, 8, 16 and 48 threads.

## Deduplication

A duplicate is the same biological observation recorded twice. The same gene in
a different isolate is a clone and is kept. Stage 04 applies four rules, in
this order, and reports what each removed:

1. **The same locus on the twin records of one sequence.** NCBI issues a genome
   both an INSDC and a RefSeq accession, so the locus appears twice. Rows are
   grouped on the nucleotide core - the accession without its RefSeq prefix and
   version - together with the strand and the end that carries the stop codon,
   and the RefSeq row survives. The start is not part of the key because RefSeq
   re-annotation can move it, leaving the two copies of one gene a few codons
   apart at the start and identical at the stop.
2. **The same locus on the twin records of one assembly.** The nucleotide core
   misses the twin wherever RefSeq gave the sequence an accession of its own: a
   complete replicon renamed (`CP...` to `NC...`), or WGS contigs scaffolded.
   The assembly core still holds the pair together, so the locus is grouped on
   it twice - with the strand and the stop end for a renamed replicon, which
   keeps its coordinates, and with the IPG query accession for a scaffolded
   contig, which does not. Only an INSDC row folds into a RefSeq row, and only
   one for one, so an assembly that carries the locus twice keeps both rows.
3. **The same locus repeated across the contigs of one assembly.** A locus that
   falls on several WGS contigs of one assembly is one observation. Rows are
   grouped on assembly, start, stop and strand.
4. **RefSeqGene.** An `NG_` record is a curated reference copy of a gene, not an
   isolate, and is dropped when the same protein is also on a genomic record.

What none of them catch is a deposit whose INSDC and RefSeq copies each annotate
one of two identical copies of the gene, but a different one. Rules 1 and 2 read
that pair as one locus written twice, because nothing in the records places the
two at different coordinates.

Every accession folded into a surviving row is kept on it as a cross-reference,
so nothing is lost, only collapsed.

## Running it

```bash
conda env create -f environment.yml
cp .env.example .env          # paths, NCBI key, reference databases
sbatch pipeline/01_search_nr.sh
```

Progress goes to `logs/<name>_<jobid>.out` and errors to the matching `.err`.

Tests for the deduplication rules, on coordinates taken from real records:

```bash
pytest tests/
```

## Citing

`CITATIONS.md` lists every tool with its version and primary publication.

## Licence

MIT.
