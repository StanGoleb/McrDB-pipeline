# MCRDB: what was built, stage by stage

A record of the pipeline that assembles the mcr (mobile colistin resistance) dataset,
the web application built on top of it, and the numbers that came out. Every figure and
every number here is regenerated from the databases by
[`jobs/summary_stats.py`](jobs/summary_stats.py) and
[`jobs/summary_figures.py`](jobs/summary_figures.py) (stage `25`), so nothing is
hand-copied.

---

## 1. Headline numbers

| | |
|---|---|
| Curated mcr protein records | **29,687** (all with a sequence) |
| Distinct source assemblies | 19,321 (1,663 records have no linked assembly) |
| Distinct source organisms | 1,055 |
| Countries of origin | 118 |
| Records with a depositor family annotation | 27,367 |
| Distinct subfamilies | 115 |
| Assemblies in the genome database | 24,329 |
| Contigs parsed | **3,342,459** (34,926 carry mcr, 3,307,533 are co-occurring) |
| Gene hits recorded | **8,305,696** |
| mcr gene hits | 34,506 |
| Antibiotic-resistance gene hits (AMRFinderPlus) | 390,351 |
| Metal-resistance gene hits (MetHMM, E ≤ 1e-5) | 5,193,880 |
| Reference search rows (all-vs-116 MMseqs2) | 8,992,201 |
| Gene-neighbourhood context genes stored | 651,909 across 31,096 contigs |
| Flanking proteins clustered by sequence | 240,105 → 11,782 orthologue groups |
| Distinct neighbourhood arrangements | 4,703 |
| Neighbourhood similarity groups | 1,185 (511 contain more than one variant) |
| clinker comparison figures rendered | 149 |

---

## 2. The pipeline, stage by stage

Every stage is a SLURM script in `pipeline/` that sources `config.sh`, activates the
`mgr` conda environment and calls a job in `jobs/`.

### Collecting the records

| Stage | What it does |
|---|---|
| `01_run_mmseqs.sh` | MMseqs2 search that finds candidate mcr proteins in the reference space. |
| `02_fetch_proteins.sh` | Fetches the protein records for every MMseqs2 hit from NCBI. |
| `03_fetch_ipg.sh` | Pulls the Identical Protein Group report for each protein, which is what links a protein to every genome that carries it. |
| `04_dedup_ipg.sh` | Conservative deduplication of the IPG records into one row per distinct protein. |
| `05_fetch_nuccore_coex.sh` | Downloads the nucleotide records (contigs) for the assemblies involved. |
| `06_parse_nuccore_coex.sh` | Parses those GenBank records into a CDS table: every gene with coordinates, strand and product. |
| `07_extract_mcr_flanks.sh` | Cuts the ±5 kb region around each mcr out of the contigs. |
| `08_annotate_nuccore_meta.sh` | Attaches contig-level metadata, including contig length. |

### Annotating the genomic context

| Stage | What it does |
|---|---|
| `09_annotate_contigs_genomad.sh` | geNomad classification of the mcr contigs: plasmid, chromosome or virus. |
| `09_annotate_contigs_mobsuite.sh` | MOB-suite: replicon and relaxase typing, predicted mobility. |
| `09_annotate_contigs_tncomp.sh` | Transposon and insertion-sequence detection. |
| `10_extract_proteins_from_gb_coex.sh`, `10_split_proteins_coex.sh` | Pulls all CDS translations out of the GenBank files and splits them into batches. |
| `11_annotate_proteins_amrfinder.sh` | AMRFinderPlus over the proteins: antibiotic-resistance genes with identity and coverage. |
| `11_annotate_proteins_metgenedb.sh` | MetGeneDB via MMseqs2, so metal-resistance genes also get identity and coverage. |
| `11_annotate_proteins_methmm.sh` | MetHMM `hmmsearch` (E ≤ 1e-5) for metal-resistance genes. |
| `11_annotate_proteins_eggnog.sh` | eggNOG functional annotation. |
| `16_annotate_coex_*.sh` | The same three annotations repeated over the co-occurring (non-mcr) contigs of the same assemblies. |

> **Correction made during this work.** `16_annotate_coex_methmm.sh` ran `hmmsearch`
> with **no E-value threshold at all**, unlike the protein-level stage which used
> `-E 1e-5`. Since `hmmsearch` reports down to E = 10 by default, the metal-resistance
> calls were badly inflated: bit scores went as low as 1.3 and 19% of hits had
> E > 1e-3. Applying the pipeline's own `1e-5` threshold removed **1,853,206 hits
> (26%)**, taking `is_mrg` from 7,047,086 to **5,193,880**. The stage now carries the
> threshold.

### Classifying the proteins

| Stage | What it does |
|---|---|
| `12_extract_dedup_seqs.sh` | Writes the deduplicated protein sequences to FASTA. |
| `13_AllVs116_mmseqs2.sh` | Searches every sequence against the **116 subfamily reference prototypes** with MMseqs2 (`-a`). This is the backbone of the classification: 8,992,201 hit rows over 25,694 query sequences. |
| `14_add_closest_ref_mmseqs.sh` | Assigns each record its closest reference family and subfamily with the identity and coverage of that call. |
| `14_annotate_ipg_dbsource.sh` | Marks the provenance of each record: reference, IPG, or found by MMseqs2. |
| `15_multicds_assembly_check.sh` | Finds assemblies carrying more than one mcr CDS and measures how similar those copies are. |

### Building the databases

| Stage | What it does |
|---|---|
| `17_build_protein_database.sh` | Builds the protein table from the deduplicated, classified records. |
| `17_build_genome_database.sh` | Builds the genome database: assemblies, contigs, and one row per gene hit with its class flags and the counts of other ARG/MRG genes on the same contig and assembly. |
| `18b_refactor_proteins.sh` | Data-model refactor: deduplication, host and date normalisation, stable `mcrdb_id`. |
| `18_build_sqlite_db.sh`, `18_build_api_files.sh` | Emits the SQLite databases the application reads. |

### Gene neighbourhoods

| Stage | What it does |
|---|---|
| `19_cluster_mcr_neighborhoods.sh` | First pass: groups the neighbourhood of every mcr by the **text** of the flanking gene products. Superseded, kept for reference. |
| `20_cluster_neighborhoods_mmseqs.sh` | Second pass: clusters the flanking **proteins** with MMseqs2 instead of their annotation text. Limited by the protein source it used. |
| `23_flankseq_cluster.sh` | The version that holds: extracts flanking protein sequences from the per-contig GenBank files in `gb/` (which cover the mcr contigs, unlike the co-occurrence FASTA) and clusters them at 50% identity / 80% coverage. **240,105 proteins over 29,228 contigs → 11,782 orthologue groups.** |
| `23b_group_neighborhoods.sh` | Reduces the loci to **4,703 distinct arrangements** and groups them greedily (Jaccard ≥ 0.5 on orthologue content) into **1,185 similarity groups**, picking per-variant representatives. |
| `24_clinker_groups.sh`, `24b_clinker_groups_only.sh` | Slices a ±7 kb GenBank window around the mcr for each representative and runs **clinker** per group: **149 comparison figures**. |
| `21_run_clinker.sh` | Earlier one-off clinker run across the most common types. |

### Other analyses

| Stage | What it does |
|---|---|
| `22_vcontact.sh` | vConTACT2 on the mcr-carrying viral contigs against ProkaryoticViralRefSeq207. |
| `25_summary.sh` | Recomputes every number and figure in this document. |

---

## 3. What the numbers show

### Composition of the dataset

![Records per family](docs/figures/fig01_family_counts.png)

The set is dominated by two lineages: **mcr-1 (12,342 records)** and **mcr-9 (10,010)**,
followed by mcr-3 (3,263) and mcr-10 (931). 2,320 records carry no usable depositor
annotation and are placed only by their closest reference.

![Collection years](docs/figures/fig05_collection_years.png)

![Top countries](docs/figures/fig06_top_countries.png)

Sampling is heavily concentrated: **China (8,017)** and the **USA (5,701)** together
account for about half of all records with a country, ahead of Australia (1,267),
Thailand (1,142) and the United Kingdom (1,104). This is a surveillance-effort bias, not
a biological result, and any global claim has to be read against it.

![Host groups](docs/figures/fig07_host_groups.png)

By host group the records are mostly **human (11,894)**, then mammal (2,445), bird
(2,241) and fish (1,416). By curated environment: 8,249 clinical, 6,008 livestock or
wildlife, 1,896 food chain, 481 wastewater, with 11,421 unspecified.

### Where mcr sits

![Contig length by class](docs/figures/fig02_contig_length_by_class.png)

Of the 34,926 mcr-carrying contigs, geNomad calls **28,594 plasmid**, **6,073
chromosome** and **259 virus**. The length distribution is clearly bimodal: plasmid
contigs dominate the small end while the chromosomal ones sit above 1 Mb. The median mcr
contig is 14,146 bp.

### How the families relate

![Family identity matrix](docs/figures/fig03_family_identity_matrix.png)

The family matrix reports the **lowest** identity between any two references of a pair,
that is the maximum divergence. It reproduces the known structure: **mcr-1 / mcr-2 /
mcr-6** form one clade (80–88%), **mcr-9 / mcr-10 / mcr-11** another (83–93%), with
mcr-3 and mcr-7 related at 70%. Unrelated pairs sit at 33–39%.

![Subfamily identity matrix](docs/figures/fig04_subfamily_identity_matrix.png)

### Quality of the resistance calls

![ARG call quality](docs/figures/fig09_arg_quality.png)

The ARG calls needed no correction: **357,201 of 390,351 (91.5%)** already satisfy
95% identity and 95% coverage, and only 29,784 fall below the relaxed 95% coverage /
75% identity tier. This is in contrast to the metal-resistance calls, which had no
threshold at all until this work (see the correction above).

### Gene neighbourhoods

![Neighbourhood groups](docs/figures/fig08_neighbourhood_groups.png)

Clustering the flanking proteins by sequence collapses the noise of free-text
annotation: the same loci that produced ~24,000 text-based types reduce to **4,703
distinct arrangements**, which group into **1,185 similarity groups** over 28,035
contigs. The distribution is steeply skewed, the largest groups holding 4,763, 4,232 and
2,000 contigs. 511 groups contain more than one variant, and those are the informative
ones: within a group the core context is conserved while the flanking insertion
sequences differ. The largest group, for example, is an mcr-9 context with a conserved
`wbuC` cupin metalloprotein whose variants differ in which IS element (IS3, IS5,
IS5/IS1182, IS26) sits beside it.

### mcr on viral contigs

vConTACT2 was run on the 259 mcr-carrying viral contigs (204 of which had called genes)
against ProkaryoticViralRefSeq207. **187 of 204 fell into a viral cluster, but 147 of
them landed in a single cluster containing only 5 reference genomes**, all
taxonomically unassigned. The mcr-carrying "viral" contigs therefore do **not** map
cleanly onto known phage taxa; they group among themselves. This is consistent with them
being prophage-like regions or borderline geNomad calls rather than recognisable phages,
and is reported here as a negative but informative result.

---

## 4. The web application

Built on the same databases, in a separate repository (`McrDB-app`):

- **Protein table** with faceted filters, typed and structured search (`AND` / `OR` /
  `NOT`), column selection persisted across sessions, CSV export, and user-defined
  collections.
- **Genome view**: every contig drawn to scale with its full CDS context, resistance
  genes and mobile elements highlighted, and the mcr neighbourhood shaded.
- **Neighbourhood comparison**: from any mcr contig, one click to the arrangement
  variants of its similarity group, drawn to scale with labelled genes and links to
  every contig carrying each variant.
- **Sequence search**: paste a protein sequence, aligned against the curated set with
  MMseqs2 (~2 s per query), one query at a time.
- **Comparative analysis** on the home page: the family and subfamily identity matrices.
- **Downloads**: whole-database SQLite bundles, a CSV of the protein table and a FASTA
  of all 29,687 sequences for local BLAST or MMseqs2.

`/api/*` is restricted to same-origin requests, so the interface works normally while
the endpoints are not exposed for bulk external scraping; bulk access goes through the
Downloads page.

---

## 5. Known limitations

- **Sampling bias.** Country, host and year distributions reflect where sequencing and
  surveillance happen, not where mcr is.
- **1,663 protein records have no linked assembly**, so no genomic context can be
  computed for them; a further 853 reference an assembly that was not in the scanned
  set. Together that is the 8.5% of records with empty context columns.
- **31 assemblies could not be retrieved** (suppressed or superseded at NCBI) and are
  absent from the genome database.
- **Neighbourhood grouping is a proxy.** Loci are grouped by shared flanking orthologues,
  not by a formal whole-locus alignment; the clinker figures per group are the alignment.
- **Source metadata is not fully curated.** The free-text isolation source has been
  normalised into host groups and environments, but the manual, alphabetised curation is
  outstanding.

---

## 6. Reproducing this document

```bash
cd McrDB-pipeline
sbatch pipeline/25_summary.sh          # stats JSON + all figures
```

Both jobs take the data directory as an argument and default to `$MCRDB_DATA_DIR`, so
they can be pointed at any copy of the databases.
