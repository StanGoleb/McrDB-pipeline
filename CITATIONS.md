# Citations

Every tool the pipeline calls, the version the published results were produced
with, and its primary publication.

> The references below are given from general knowledge of these tools, not from
> a literature search performed here. Verify each one against the publication
> before submitting anything that cites it, and add the DOIs at that point.

## Sequence search and clustering

**MMseqs2** 17.b804f. Homology search against nr (stage 01), against the
reference prototypes (stage 13) and against MetGeneDB (stage 11); orthologue
clustering of the flanking proteins (stages 23, 34, 37).
Steinegger M, Söding J. MMseqs2 enables sensitive protein sequence searching for
the analysis of massive data sets. *Nature Biotechnology*, 2017.

**BLAST+** 2.17.0. Used by AMRFinderPlus and by TnComp_finder.
Camacho C, Coulouris G, Avagyan V, et al. BLAST+: architecture and applications.
*BMC Bioinformatics*, 2009.

**HMMER** 3.4 (`hmmsearch`). Profile searches against the MetHMM metal
resistance profiles (stages 11, 16).
Eddy SR. Accelerated profile HMM searches. *PLoS Computational Biology*, 2011.

## Annotation

**AMRFinderPlus** 4.0.23. Antimicrobial resistance genes (stages 11, 16).
Feldgarden M, Brover V, Gonzalez-Escalona N, et al. AMRFinderPlus and the
Reference Gene Catalog facilitate examination of the genomic links among
antimicrobial resistance, stress response, and virulence. *Scientific Reports*,
2021.

**eggNOG-mapper** 2.1.12 and 2.1.13. Orthology assignment and functional
categories (stages 11, 33).
Cantalapiedra CP, Hernández-Plaza A, Letunic I, Bork P, Huerta-Cepas J.
eggNOG-mapper v2: functional annotation, orthology assignments, and domain
prediction at the metagenomic scale. *Molecular Biology and Evolution*, 2021.

**Prodigal** 2.6.3. Gene prediction, called by geNomad and by TnComp_finder.
Hyatt D, Chen GL, LoCascio PF, Land ML, Larimer FW, Hauser LJ. Prodigal:
prokaryotic gene recognition and translation initiation site identification.
*BMC Bioinformatics*, 2010.

**Biopython** 1.85. GenBank parsing and the locus slices the figures are drawn
from (stages 06, 21, 24, 30).
Cock PJA, Antao T, Chang JT, et al. Biopython: freely available Python tools for
computational molecular biology and bioinformatics. *Bioinformatics*, 2009.

## Mobile elements and genomic context

**geNomad** 1.11.1. Chromosome, plasmid or virus assignment per contig (stage 09).
Camargo AP, Roux S, Schulz F, et al. Identification of mobile genetic elements
with geNomad. *Nature Biotechnology*, 2024.

**MOB-suite** 3.1.9. Plasmid replicon typing, relaxase and mate-pair formation
system detection (stage 09).
Robertson J, Nash JHE. MOB-suite: software tools for clustering, reconstruction
and typing of plasmids from draft assemblies. *Microbial Genomics*, 2018.

**IslandPath-DIMOB** 1.0.6. Genomic island prediction on chromosomal contigs
(stage 27).
Bertelli C, Brinkman FSL. Improved genomic island predictions with
IslandPath-DIMOB. *Bioinformatics*, 2018.

**TnComp_finder**. Composite transposon and insertion sequence detection
(stage 09). Installed from its source repository; no version string is exposed
by the tool. Cite the repository it was obtained from.

## Comparative genomics

**clinker** 0.0.32. Locus comparison figures for the neighbourhood groups
(stages 21, 24, 35).
Gilchrist CLM, Chooi YH. clinker & clustermap.js: automatic generation of gene
cluster comparison figures. *Bioinformatics*, 2021.

**vConTACT2** 0.11.3. Viral taxonomy by shared gene content (stages 22, 32).
Bin Jang H, Bolduc B, Zablocki O, et al. Taxonomic assignment of uncultivated
prokaryotic virus genomes is enabled by gene-sharing networks. *Nature
Biotechnology*, 2019.

**BiG-SCAPE**. Independent grouping of the loci, as a cross-check on the
neighbourhood grouping (stage 36).
Navarro-Muñoz JC, Selem-Mojica N, Mullowney MW, et al. A computational framework
to explore large-scale biosynthetic diversity. *Nature Chemical Biology*, 2020.

## Reference data

**NCBI nr**, **RefSeq**, **GenBank**, **Identical Protein Groups** and
**BioSample**, accessed through the NCBI E-utilities. Cite NCBI's own
description of the resources used.

**AMRFinderPlus Reference Gene Catalog**, distributed with AMRFinderPlus; see the
AMRFinderPlus citation above.

**MetGeneDB** and **MetHMM**, the metal resistance gene database and profile HMM
set used at stages 11 and 16. Cite the source each database was obtained from.

**geNomad database** and **eggNOG database**, distributed with their respective
tools; see the citations above.

## Infrastructure

**SLURM Workload Manager**, used to schedule every stage.
Yoo AB, Jette MA, Grondona M. SLURM: Simple Linux Utility for Resource
Management. In *Job Scheduling Strategies for Parallel Processing*, 2003.
