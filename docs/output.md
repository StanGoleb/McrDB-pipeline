# Output

Everything is written under `$MGR_ROOT/data`. Nothing is in git; `DATA.md`
records the footprint and what is re-downloadable.

## What the application consumes

Three SQLite databases and one directory of figures. Stage 25 gathers them into
the directory the web application mounts read-only.

| file | written by | contents |
|------|-----------|----------|
| `proteins.sqlite` | 18, 18b | one row per deduplicated mcr protein record: the family and subfamily call, the closest reference with its identity and coverage, host taxonomy down to species, geography, collection year and date precision, and the accessions that were collapsed into it |
| `genomes.sqlite` | 17, 31, 23b, 27 | `contigs` with the geNomad class, MOB-suite replicon typing and TnComp elements; `hits` with every annotation call; `contig_cds` the windowed CDS table the gene maps are drawn from; `contig_group`, `contig_variant`, `group_variant_genes` for the neighbourhood grouping; `islands` |
| `mmseqs_index.sqlite` | 18 | every alignment of every record against the 116 reference prototypes, which is what the identity and coverage filters query |
| `clinker_groups/` | 24, 35 | one self-contained interactive HTML figure per neighbourhood group |

## Intermediates, by stage

### Collecting the records

| stage | writes |
|-------|--------|
| `01_run_mmseqs` | `data/mmseqs/raw/` the search results against nr, plus the query database |
| `02_fetch_proteins` | the protein sequences of every hit |
| `03_fetch_ipg` | `data/ipg/` the raw Identical Protein Group tables |
| `04_dedup_ipg` | `data/ipg/` the deduplicated table, one row per locus per assembly |
| `05_fetch_nuccore_coex` | `data/nuccore/gb_coex/` the GenBank record of every carrying contig, around 288 GB before compression |
| `06_parse_nuccore_coex` | contig metadata and the CDS table |
| `07_extract_mcr_flanks` | `data/results/flanks/` the region around each mcr gene at `FLANK_BP` either side |
| `08_annotate_nuccore_meta` | normalised contig and source metadata |
| `26_fetch_biosample` | `data/biosample.jsonl` the BioSample attributes per assembly |

### Annotation

| stage | writes |
|-------|--------|
| `09_annotate_contigs_genomad` | `data/results/genomad/` the full geNomad output tree: `aggregated_classification/` the per-contig scores the application stores, `summary/` the per-virus and per-plasmid tables with topology and coordinates, `find_proviruses/` the coordinates of each integrated provirus inside its host sequence |
| `09_annotate_contigs_mobsuite` | `data/results/mobsuite/` replicon, relaxase and mate-pair formation typing |
| `09_annotate_contigs_tncomp` | `data/results/tncomp/` transposon and insertion sequence hits |
| `10_*` | the CDS proteins, sharded into batches of 10,000 |
| `11_annotate_proteins_amrfinder` | `data/results/amrfinder/` one table per batch |
| `11_annotate_proteins_metgenedb` | `data/results/metgenedb/` MMseqs2 hits against MetGeneDB |
| `11_annotate_proteins_methmm` | `data/results/methmm/` `hmmsearch` table output |
| `11_annotate_proteins_eggnog` | `data/results/eggnog/` the full eggNOG-mapper annotation, 3.2 GB |
| `16_annotate_coex_*` | the same three, under `*_coex/`, for the co-occurring contigs |
| `27_annotate_islands_dimob` | `data/results/islands/` island coordinates per chromosomal contig |
| `33_parse_eggnog` | the reduced, joinable eggNOG table |

The geNomad tree is worth knowing in detail, because the per-contig
classification is a summary of it. `summary/*_virus_summary.tsv` carries a
`topology` column that says whether the call covers the whole sequence or only a
region, and a `coordinates` column giving that region;
`find_proviruses/*_provirus.tsv` gives the same coordinates as `source_seq`,
`start`, `end`. A contig classified as virus is not necessarily a free virus,
and these two files are where that distinction lives.

### Classification

| stage | writes |
|-------|--------|
| `12_extract_dedup_seqs` | the distinct sequences |
| `13_AllVs116_mmseqs2` | `data/results/AllVs116/mmseqsAllVs116_2.m8` every alignment against the 116 prototypes |
| `14_add_closest_ref_mmseqs` | the closest-reference call per record |
| `14_annotate_ipg_dbsource` | the database source per accession |
| `15_multicds_assembly_check` | a list of rows sharing an assembly or nucleotide accession, for reading by hand |

### Neighbourhoods

| stage | writes |
|-------|--------|
| `23_flankseq_cluster` | `data/results/neighborhoods/flankseq/` `flank_proteins.faa` the flanking proteins, `flank_meta.tsv` their coordinates, `clust_cluster.tsv` the clustering at 50% identity |
| `37_flankseq_cluster_levels` | `clust_id60_cluster.tsv`, `clust_id70_*`, `clust_id80_*`, `clust_id90_*`, the same clustering at four levels |
| `23b_group_neighborhoods` | `neighborhood_group_map.tsv` which group each contig belongs to, `neighborhood_variant_map.tsv` which variant, `neighborhood_group_reps.tsv` the representative locus of each variant |
| `24_clinker_groups`, `35_clinker_groups_full` | `data/results/clinker_groups/` and `clinker_groups_full/` one HTML figure per group |
| `34_flankseq_threshold_sweep` | the grouping recomputed across identity 0.3 to 0.9, for the sensitivity check |
| `36_bigscape` | `data/results/bigscape/` the independent grouping |

### Further analyses

| stage | writes |
|-------|--------|
| `22_vcontact` | `data/results/vcontact/out/genome_by_genome_overview.csv`, which cluster each contig falls in and which reference phages share it |
| `32_vcontact_plasmids` | the same for the large plasmids |
| `28_fetch_parse_candidate_cds` | gene context for the candidates with no family call |
| `30_parse_gb_missing_cds` | CDS for the mcr contigs stage 06 does not read |
| `25_summary` | the reported numbers and figures, recomputed from the finished databases |

## Curation between the pipeline and the application

The databases as they leave stage 25 are not yet what the application serves.
The scripts in the application repository under `curation/` complete the mcr loci
the annotation join missed, rebuild the CDS table so it covers every contig with
a located mcr gene, load the island calls and the neighbourhood grouping, derive
the genus and species columns, attach the four clustering levels, and remove the
threefold duplication in the TnComp results. That repository documents the order
they must run in; skipping them leaves the application working but quietly
incomplete.

## The threshold sweep

`docs/threshold_sweep.tsv` is the result of stage 34 on the shipped data, kept in
the repository so the sensitivity claim can be checked without re-running it.

Reading it: the number of distinct arrangements sits between 7,556 and 7,797
across clustering identity 0.3 to 0.9, a spread of 3.2 percent, while the number
of orthologue groups those arrangements are built from rises from 6,922 to
9,502, 37 percent more. The grouping does not rest on where the family boundary
is drawn. The Jaccard threshold is the opposite: at identity 0.5 it gives 835
groups at 0.3, 1,539 at 0.5 and 3,259 at 0.7. That one is a choice, and any
statement about how many distinct contexts exist means "at Jaccard 0.5".

At the shipped thresholds the table reads 7,641 arrangements over 1,539 groups,
which is what the database holds. The two agree because both were computed from
the same flanking proteins; when they disagree, one of them was run against a
stale copy, which is what happened to the table this replaces.
