# Cytowania

*To jest polska wersja [CITATIONS.md](CITATIONS.md); oba dokumenty opisują to samo i niosą te
same liczby.*

Każde narzędzie wywoływane przez pipeline, wersja, w której powstały
opublikowane wyniki, oraz publikacja źródłowa. Same opisy bibliograficzne
pozostają w oryginale.

> Poniższe odwołania podano z ogólnej znajomości tych narzędzi, a nie na podstawie
> przeprowadzonego tutaj przeglądu literatury. Zweryfikuj każde z nich względem
> publikacji przed złożeniem czegokolwiek, co je cytuje, i dopiero wtedy uzupełnij
> numery DOI.

## Przeszukiwanie sekwencji i klastrowanie

**MMseqs2** 17.b804f. Przeszukiwanie homologii względem nr (etap 01), względem
prototypów referencyjnych (etap 13) i względem MetGeneDB (etap 11); klastrowanie
ortologiczne białek flankujących (etapy 23, 34, 37).
Steinegger M, Söding J. MMseqs2 enables sensitive protein sequence searching for
the analysis of massive data sets. *Nature Biotechnology*, 2017.

**BLAST+** 2.17.0. Używany przez AMRFinderPlus i przez TnComp_finder.
Camacho C, Coulouris G, Avagyan V, et al. BLAST+: architecture and applications.
*BMC Bioinformatics*, 2009.

**HMMER** 3.4 (`hmmsearch`). Przeszukiwanie profilowe względem profili oporności
na metale MetHMM (etapy 11, 16).
Eddy SR. Accelerated profile HMM searches. *PLoS Computational Biology*, 2011.

## Adnotacja

**AMRFinderPlus** 4.0.23. Geny oporności na antybiotyki (etapy 11, 16).
Feldgarden M, Brover V, Gonzalez-Escalona N, et al. AMRFinderPlus and the
Reference Gene Catalog facilitate examination of the genomic links among
antimicrobial resistance, stress response, and virulence. *Scientific Reports*,
2021.

**eggNOG-mapper** 2.1.12 i 2.1.13. Przypisanie ortologii i kategorii
funkcjonalnych (etapy 11, 33).
Cantalapiedra CP, Hernández-Plaza A, Letunic I, Bork P, Huerta-Cepas J.
eggNOG-mapper v2: functional annotation, orthology assignments, and domain
prediction at the metagenomic scale. *Molecular Biology and Evolution*, 2021.

**Prodigal** 2.6.3. Predykcja genów, wywoływana przez geNomada i TnComp_finder.
Hyatt D, Chen GL, LoCascio PF, Land ML, Larimer FW, Hauser LJ. Prodigal:
prokaryotic gene recognition and translation initiation site identification.
*BMC Bioinformatics*, 2010.

**Biopython** 1.85. Parsowanie GenBanku i wycinki loci, z których rysowane są
figury (etapy 06, 21, 24, 30).
Cock PJA, Antao T, Chang JT, et al. Biopython: freely available Python tools for
computational molecular biology and bioinformatics. *Bioinformatics*, 2009.

## Elementy mobilne i kontekst genomowy

**geNomad** 1.11.1. Przypisanie kontiga do chromosomu, plazmidu lub wirusa (etap 09).
Camargo AP, Roux S, Schulz F, et al. Identification of mobile genetic elements
with geNomad. *Nature Biotechnology*, 2024.

**MOB-suite** 3.1.9. Typowanie replikonu plazmidu oraz wykrywanie relaksazy
i systemu tworzenia par (etap 09).
Robertson J, Nash JHE. MOB-suite: software tools for clustering, reconstruction
and typing of plasmids from draft assemblies. *Microbial Genomics*, 2018.

**IslandPath-DIMOB** 1.0.6. Predykcja wysp genomowych na kontigach chromosomowych
(etap 27).
Bertelli C, Brinkman FSL. Improved genomic island predictions with
IslandPath-DIMOB. *Bioinformatics*, 2018.

**TnComp_finder**. Wykrywanie transpozonów złożonych i sekwencji insercyjnych
(etap 09). Zainstalowany z repozytorium źródłowego; narzędzie nie udostępnia
numeru wersji. Cytuj repozytorium, z którego został pobrany.

## Genomika porównawcza

**clinker** 0.0.32. Figury porównania loci dla grup sąsiedztwa
(etapy 21, 24, 35).
Gilchrist CLM, Chooi YH. clinker & clustermap.js: automatic generation of gene
cluster comparison figures. *Bioinformatics*, 2021.

**vConTACT2** 0.11.3. Taksonomia wirusów na podstawie współdzielonej zawartości
genowej (etapy 22, 32).
Bin Jang H, Bolduc B, Zablocki O, et al. Taxonomic assignment of uncultivated
prokaryotic virus genomes is enabled by gene-sharing networks. *Nature
Biotechnology*, 2019.

**BiG-SCAPE**. Niezależne grupowanie loci, jako kontrola krzyżowa grupowania
sąsiedztw (etap 36).
Navarro-Muñoz JC, Selem-Mojica N, Mullowney MW, et al. A computational framework
to explore large-scale biosynthetic diversity. *Nature Chemical Biology*, 2020.

## Dane referencyjne

**NCBI nr**, **RefSeq**, **GenBank**, **Identical Protein Groups** oraz
**BioSample**, udostępniane przez NCBI E-utilities. Cytuj opis zasobów podany
przez samo NCBI.

**AMRFinderPlus Reference Gene Catalog**, dystrybuowany razem z AMRFinderPlus;
patrz cytowanie AMRFinderPlus powyżej.

**MetGeneDB** i **MetHMM**, baza genów oporności na metale oraz zestaw profili
HMM używane na etapach 11 i 16. Cytuj źródło, z którego pobrano każdą z baz.

**baza geNomad** i **baza eggNOG**, dystrybuowane razem z odpowiadającymi im
narzędziami; patrz cytowania powyżej.

## Infrastruktura

**SLURM Workload Manager**, używany do kolejkowania każdego etapu.
Yoo AB, Jette MA, Grondona M. SLURM: Simple Linux Utility for Resource
Management. In *Job Scheduling Strategies for Parallel Processing*, 2003.
