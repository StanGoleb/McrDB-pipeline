# Wyniki

*To jest polska wersja [output.md](output.md); oba dokumenty opisują to samo i niosą te
same liczby.*

Wszystko zapisywane jest pod `$MGR_ROOT/data`. Nic nie trafia do gita; `DATA.md`
notuje zajętość i to, co da się pobrać ponownie.

## Co konsumuje aplikacja

Trzy bazy SQLite i jeden katalog figur. Etap 25 zbiera je do katalogu, który
aplikacja webowa montuje tylko do odczytu.

| plik | zapisywany przez | zawartość |
|------|-----------|----------|
| `proteins.sqlite` | 18, 18b | jeden wiersz na zdeduplikowany rekord białka mcr: przypisanie rodziny i podrodziny, najbliższa referencja z identycznością i pokryciem, taksonomia gospodarza aż do gatunku, geografia, rok zbioru i precyzja daty oraz akcesje, które zostały w nim scalone |
| `genomes.sqlite` | 17, 31, 23b, 27 | `contigs` z klasą geNomada, typowaniem replikonu MOB-suite i elementami TnComp; `hits` z każdym trafieniem adnotacji; `contig_cds`, czyli okienkowa tabela CDS, z której rysowane są mapy genów; `contig_group`, `contig_variant`, `group_variant_genes` na potrzeby grupowania sąsiedztw; `islands` |
| `mmseqs_index.sqlite` | 18 | każde uliniowienie każdego rekordu względem 116 prototypów referencyjnych, czyli to, o co pytają filtry identyczności i pokrycia |
| `clinker_groups/` | 24, 35 | jedna samodzielna interaktywna figura HTML na grupę sąsiedztwa |

## Produkty pośrednie, etap po etapie

### Zbieranie rekordów

| etap | zapisuje |
|-------|--------|
| `01_run_mmseqs` | `data/mmseqs/raw/` wyniki przeszukania bazy nr wraz z bazą zapytań |
| `02_fetch_proteins` | sekwencje białkowe każdego trafienia |
| `03_fetch_ipg` | `data/ipg/` surowe tabele Identical Protein Group |
| `04_dedup_ipg` | `data/ipg/` tabela po deduplikacji, jeden wiersz na locus na assembly |
| `05_fetch_nuccore_coex` | `data/nuccore/gb_coex/` rekord GenBank każdego niosącego kontiga, około 288 GB przed kompresją |
| `06_parse_nuccore_coex` | metadane kontigów i tabela CDS |
| `07_extract_mcr_flanks` | `data/results/flanks/` region wokół każdego genu mcr, po `FLANK_BP` z każdej strony |
| `08_annotate_nuccore_meta` | znormalizowane metadane kontiga i źródła |
| `26_fetch_biosample` | `data/biosample.jsonl` atrybuty BioSample per assembly |

### Adnotacja

| etap | zapisuje |
|-------|--------|
| `09_annotate_contigs_genomad` | `data/results/genomad/` pełne drzewo wyjścia geNomada: `aggregated_classification/` wyniki punktowe per kontig, które przechowuje aplikacja, `summary/` tabele per wirus i per plazmid z topologią i koordynatami, `find_proviruses/` koordynaty każdego zintegrowanego prowirusa wewnątrz sekwencji gospodarza |
| `09_annotate_contigs_mobsuite` | `data/results/mobsuite/` typowanie replikonu, relaksazy i systemu tworzenia par |
| `09_annotate_contigs_tncomp` | `data/results/tncomp/` trafienia transpozonów i sekwencji insercyjnych |
| `10_*` | białka CDS, podzielone na porcje po 10 000 |
| `11_annotate_proteins_amrfinder` | `data/results/amrfinder/` jedna tabela na porcję |
| `11_annotate_proteins_metgenedb` | `data/results/metgenedb/` trafienia MMseqs2 względem MetGeneDB |
| `11_annotate_proteins_methmm` | `data/results/methmm/` wyjście tabelaryczne `hmmsearch` |
| `11_annotate_proteins_eggnog` | `data/results/eggnog/` pełna adnotacja eggNOG-mapper, 3,2 GB |
| `16_annotate_coex_*` | te same trzy, pod `*_coex/`, dla kontigów współwystępujących |
| `27_annotate_islands_dimob` | `data/results/islands/` koordynaty wysp per kontig chromosomowy |
| `33_parse_eggnog` | zredukowana, złączalna tabela eggNOG |

Drzewo geNomada warto znać szczegółowo, bo klasyfikacja per kontig jest jego
podsumowaniem. `summary/*_virus_summary.tsv` niesie kolumnę `topology`, mówiącą,
czy przypisanie obejmuje całą sekwencję, czy tylko region, oraz kolumnę
`coordinates` podającą ten region; `find_proviruses/*_provirus.tsv` podaje te
same koordynaty jako `source_seq`, `start`, `end`. Kontig sklasyfikowany jako
wirus nie musi być wolnym wirusem, a te dwa pliki są miejscem, w którym to
rozróżnienie żyje.

### Klasyfikacja

| etap | zapisuje |
|-------|--------|
| `12_extract_dedup_seqs` | odrębne sekwencje |
| `13_AllVs116_mmseqs2` | `data/results/AllVs116/mmseqsAllVs116_2.m8` każde uliniowienie względem 116 prototypów |
| `14_add_closest_ref_mmseqs` | przypisanie najbliższej referencji per rekord |
| `14_annotate_ipg_dbsource` | źródłowa baza danych per akcesja |
| `15_multicds_assembly_check` | lista wierszy dzielących assembly lub akcesję nukleotydową, do przeczytania ręcznie |

### Sąsiedztwa

| etap | zapisuje |
|-------|--------|
| `23_flankseq_cluster` | `data/results/neighborhoods/flankseq/` `flank_proteins.faa` białka flankujące, `flank_meta.tsv` ich koordynaty, `clust_cluster.tsv` klastrowanie przy 50% identyczności |
| `37_flankseq_cluster_levels` | `clust_id60_cluster.tsv`, `clust_id70_*`, `clust_id80_*`, `clust_id90_*`, to samo klastrowanie na czterech poziomach |
| `23b_group_neighborhoods` | `neighborhood_group_map.tsv` do której grupy należy każdy kontig, `neighborhood_variant_map.tsv` do którego wariantu, `neighborhood_group_reps.tsv` reprezentatywne locus każdego wariantu |
| `24_clinker_groups`, `35_clinker_groups_full` | `data/results/clinker_groups/` oraz `clinker_groups_full/` jedna figura HTML na grupę |
| `34_flankseq_threshold_sweep` | grupowanie przeliczone dla identyczności od 0,3 do 0,9, na potrzeby kontroli wrażliwości |
| `36_bigscape` | `data/results/bigscape/` niezależne grupowanie |

### Analizy dodatkowe

| etap | zapisuje |
|-------|--------|
| `22_vcontact` | `data/results/vcontact/out/genome_by_genome_overview.csv`, do którego klastra trafia każdy kontig i które referencyjne fagi go z nim dzielą |
| `32_vcontact_plasmids` | to samo dla dużych plazmidów |
| `28_fetch_parse_candidate_cds` | kontekst genowy dla kandydatów bez przypisanej rodziny |
| `30_parse_gb_missing_cds` | CDS dla kontigów mcr, których etap 06 nie czyta |
| `25_summary` | raportowane liczby i figury, przeliczone z gotowych baz |

## Kuracja pomiędzy pipeline'em a aplikacją

Bazy w postaci, w jakiej opuszczają etap 25, nie są jeszcze tym, co serwuje
aplikacja. Skrypty w repozytorium aplikacji, w katalogu `curation/`, uzupełniają
loci mcr pominięte przy złączeniu adnotacji, przebudowują tabelę CDS tak, by
obejmowała każdy kontig ze zlokalizowanym genem mcr, wczytują przypisania wysp
i grupowanie sąsiedztw, wyprowadzają kolumny rodzaju i gatunku, dołączają cztery
poziomy klastrowania oraz usuwają potrójne zduplikowanie w wynikach TnComp. Tamto
repozytorium dokumentuje kolejność, w jakiej muszą zostać uruchomione; ich
pominięcie zostawia aplikację działającą, ale po cichu niekompletną.

## Przegląd progów

`docs/threshold_sweep.tsv` to wynik etapu 34 na dostarczanych danych, trzymany
w repozytorium po to, by dało się sprawdzić twierdzenie o wrażliwości bez
ponownego uruchamiania.

Jak to czytać: liczba odrębnych układów mieści się między 7 556 a 7 797 przy
identyczności klastrowania od 0,3 do 0,9, czyli rozrzut 3,2 procent, podczas gdy
liczba grup ortologów, z których te układy są zbudowane, rośnie z 6 922 do
9 502, czyli o 37 procent więcej. Grupowanie nie opiera się więc na tym, gdzie
przebiega granica rodziny. Z progiem Jaccarda jest odwrotnie: przy identyczności
0,5 daje on 835 grup przy 0,3, 1 539 przy 0,5 i 3 259 przy 0,7. Ten jest wyborem,
a każde stwierdzenie o tym, ile odrębnych kontekstów istnieje, znaczy „przy
Jaccardzie 0,5".

Przy dostarczanych progach tabela pokazuje 7 641 układów w 1 539 grupach, czyli
tyle, ile trzyma baza. Obie liczby się zgadzają, bo policzono je z tych samych
białek flankujących; gdy się nie zgadzają, jedną z nich uruchomiono na
nieaktualnej kopii — i to właśnie przydarzyło się tabeli, którą ta zastępuje.
