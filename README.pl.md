# Pipeline McrDB

*Polska wersja [README.md](README.md).*

Buduje bazy stojące za **MCRDB**, katalogiem genów mobilnej oporności na kolistynę
(*mcr*) i ich kontekstu genomowego. Przeszukuje NCBI od prototypów referencyjnych
MCR, odzyskuje genom każdego homologu, adnotuje kontig i geny wokół niego,
deduplikuje do jednego wiersza na obserwację i zapisuje SQLite.

Aplikacja webowa jest w osobnym repozytorium (McrDB-app).

## Wyniki

| plik | zawartość |
|------|----------|
| `proteins.sqlite` | jeden wiersz na zdeduplikowany rekord białka mcr: przypisanie rodziny i podrodziny, najbliższa referencja, taksonomia gospodarza, geografia, data zbioru |
| `genomes.sqlite` | kontigi, assembly, trafienia adnotacji, okienkowa tabela CDS, grupy sąsiedztw i warianty, wyspy genomowe |
| `mmseqs_index.sqlite` | każde uliniowienie względem 116 prototypów referencyjnych |
| `clinker_groups/` | jedna interaktywna figura porównania loci na grupę sąsiedztwa |

## Pipeline

![Pipeline jako graf skierowany](docs/figures/fig27_pipeline.png)

Etapy to numerowane skrypty SLURM uruchamiane z katalogu głównego repozytorium.
Każdy robi `source config.sh`, aktywuje swoje środowisko conda i wywołuje Pythona
z `jobs/`. Numer wyznacza kolejność; fazy są sekwencyjne, etapy wewnątrz fazy
niezależne, o ile nie zapisano inaczej. Figurę odtwarza
`python3 utils/make_pipeline_figure.py docs/figures`.

### 1. Zbieranie rekordów

| etap | narzędzie | co robi | parametry |
|-------|------|--------------|------------|
| `01_run_mmseqs` | MMseqs2 | przeszukanie prototypów MCR względem nr | `-s 7.5 --min-seq-id 0.4 -c 0.7`, cov-mode 1 |
| `02_fetch_proteins` | NCBI eutils | sekwencja każdego trafienia | |
| `03_fetch_ipg` | NCBI eutils | Identical Protein Group dla każdego białka | |
| `04_dedup_ipg` | | zwinięcie redundancji współrzędnych wewnątrz assembly | patrz Deduplikacja |
| `05_fetch_nuccore_coex` | NCBI eutils | rekord GenBank każdego niosącego kontiga | |
| `06_parse_nuccore_coex` | Biopython | metadane kontiga i CDS | |
| `07_extract_mcr_flanks` | | region wokół każdego genu mcr | `FLANK_BP` = 10 kb z każdej strony |
| `08_annotate_nuccore_meta` | | normalizacja metadanych kontiga i źródła | |
| `26_fetch_biosample` | NCBI eutils | gospodarz, źródło izolacji, geografia, data zbioru | |

Etap 01 definiuje zbiór kandydatów. Przypisanie rodziny następuje na etapie 14,
względem prototypów referencyjnych.

### 2. Adnotacja kontekstu genomowego

| etap | narzędzie | co robi | parametry |
|-------|------|--------------|------------|
| `09_annotate_contigs_genomad` | geNomad | chromosom / plazmid / wirus na kontig | `end-to-end`, 24 threads |
| `09_annotate_contigs_mobsuite` | MOB-suite | typ replikonu, relaksaza, system MPF | |
| `09_annotate_contigs_tncomp` | TnComp_finder | transpozony i sekwencje insercyjne | |
| `10_extract_proteins_from_gb_coex`, `10_split_proteins_coex` | | podział białek CDS na porcje | po 10 000 |
| `11_annotate_proteins_amrfinder` | AMRFinderPlus | geny oporności | tryb białkowy `-p` |
| `11_annotate_proteins_metgenedb` | MMseqs2 | geny oporności na metale względem MetGeneDB | |
| `11_annotate_proteins_methmm` | HMMER `hmmsearch` | profile oporności na metale | `-E 1e-5` |
| `11_annotate_proteins_eggnog` | eggNOG-mapper | ortologia i kategorie funkcjonalne | |
| `16_annotate_coex_*` | | etapy 11 powtórzone na kontigach współwystępujących | te same progi |
| `27_annotate_islands_dimob` | IslandPath-DIMOB | wyspy genomowe na kontigach chromosomowych | |
| `33_parse_eggnog` | | redukcja wyjścia eggNOG do pól złączalnych | |

### 3. Klasyfikacja rekordów

| etap | narzędzie | co robi | parametry |
|-------|------|--------------|------------|
| `12_extract_dedup_seqs` | | odrębne sekwencje | |
| `13_AllVs116_mmseqs2` | MMseqs2 | każda odrębna sekwencja względem 116 prototypów | `--alignment-mode 3`, globalne |
| `14_add_closest_ref_mmseqs` | | przypisanie najbliższej referencji na rekord | |
| `14_annotate_ipg_dbsource` | | baza źródłowa na akcesję | |
| `15_multicds_assembly_check` | | wiersze dzielące assembly lub akcesję nukleotydową | poza standardowym przebiegiem |

### 4. Budowa baz

| etap | co robi |
|-------|--------------|
| `17_build_protein_database`, `17_build_genome_database` | złożenie tabel |
| `18b_refactor_proteins` | deduplikacja na poziomie sekwencji, normalizacja gospodarza i dat, stabilne `mcrdb_id` |
| `18_build_sqlite_db`, `18_build_api_files` | zapis tego, co czyta aplikacja |
| `31_build_contig_cds` | okienkowa tabela CDS na potrzeby map genów |

### 5. Sąsiedztwa genowe

| etap | narzędzie | co robi | parametry |
|-------|------|--------------|------------|
| `23_flankseq_cluster` | MMseqs2 `easy-cluster` | klastrowanie białek flankujących w rodziny genów | `--min-seq-id 0.5 -c 0.8 --cov-mode 0` |
| `37_flankseq_cluster_levels` | MMseqs2 `easy-cluster` | to samo na czterech poziomach identyczności | `--min-seq-id 0.6 / 0.7 / 0.8 / 0.9` |
| `23b_group_neighborhoods` | | loci do odrębnych układów, grupowane po współdzielonej zawartości rodzin | Jaccard 0.5 |
| `24_clinker_groups` | clinker | jedna figura porównawcza na grupę | `CLINKER_TOP_GROUPS` = 150, up to 30 variants per figure |
| `35_clinker_groups_full` | clinker | figury bez limitu dla grup powyżej 30 wariantów | |
| `34_flankseq_threshold_sweep` | MMseqs2 | łańcuch przeliczony w zakresie obu progów | `--min-seq-id` 0.3 – 0.9, Jaccard 0.3 / 0.5 / 0.7 |
| `36_bigscape` | BiG-SCAPE | niezależne grupowanie, jako kontrola krzyżowa | |

Rodziny genów definiuje sekwencja, nie tekst adnotacji.

### 6. Analizy dodatkowe

| etap | narzędzie | pytanie |
|-------|------|----------|
| `22_vcontact` | vConTACT2 | czy kontigi nazwane przez geNomada wirusami odpowiadają opisanym taksonom fagów |
| `32_vcontact_plasmids` | vConTACT2 | czy mcr jeździ na fago-plazmidzie |
| `28_fetch_parse_candidate_cds` | | kontekst genowy kandydatów bez przypisanej rodziny |
| `30_parse_gb_missing_cds` | Biopython | CDS dla kontigów mcr, których etap 06 nie czyta |
| `25_summary` | | przeliczenie każdej raportowanej liczby i figury z baz |
| `29_compress_gb_archive` | | kompresja archiwum GenBank |

Etapy `19`–`21` to zastąpione grupowanie sąsiedztw, trzymane dla proweniencji
i poza przebiegiem. Etapy oznaczone *coex* obsługują kontigi z więcej niż jednym
genem mcr i należą do standardowego przebiegu.

## Wymagania

SLURM i poniższe środowiska conda. Wersje takie, w jakich powstały opublikowane
wyniki.

| środowisko | oprogramowanie | wersja |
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
| `tncomp` | TnComp_finder | ze źródeł |
| `clinkerg` | clinker | 0.0.32 |
| `vcontact2` | vConTACT2 | 0.11.3 |
| `islandpath` | IslandPath-DIMOB | 1.0.6 |

### `.env`

`cp .env.example .env`, następnie wypełnij:

| zmienna | wartość |
|----------|-------|
| `MGR_ROOT` | katalog główny projektu z `data/`, `logs/`, `results/`, `tmp/`, `tools/` |
| `NCBI_API_KEY`, `EDIRECT_EMAIL` | poświadczenia NCBI; bez klucza etapy pobierające chodzą na jednej trzeciej przepustowości |
| `CONDA_SH` | `<miniconda>/etc/profile.d/conda.sh` |
| `NR_DB` | NCBI nr jako baza MMseqs2 |
| `AMRFINDER_DB`, `METGENEDB_DB`, `MOBSUITE_DB`, `EGGNOG_DB`, `GENOMAD_DB`, `METHMM_DB` | lokalne kopie baz referencyjnych |
| `TNCOMP_FINDER`, `BLAST_BIN` | ścieżka do `TnComp_finder.py` oraz katalog `bin/` BLAST+, który wywołuje AMRFinderPlus |

`.env` jest w `.gitignore` i zawiera prawdziwy klucz API. Nigdy go nie commituj.

## Uruchamianie

```bash
cp .env.example .env
sbatch pipeline/01_run_mmseqs.sh
```

Każdy etap uruchamiaj **z katalogu głównego repozytorium**: zależą od tego
`source config.sh`, względne ścieżki `logs/` i `python3 jobs/...`. Postęp trafia
do `logs/<nazwa>_<jobid>.out`, błędy do odpowiadającego `.err`.

Pełny przebieg zajmuje kilka dni, w większości na pobieraniach z NCBI (02, 03,
05, 26) i adnotacji białek (11). Etapy pobierające ogranicza NCBI, więc więcej
rdzeni ich nie przyspieszy.

### Zasoby

Każdy skrypt ma własne `#SBATCH`. Najcięższe:

| etap | rdzenie | pamięć |
|-------|------|--------|
| `01_run_mmseqs` | 40 | 500 GB |
| `06_parse_nuccore_coex`, `07_extract_mcr_flanks` | | 120 GB |
| `09_annotate_contigs_genomad`, `09_annotate_contigs_mobsuite` | 24 | 120 GB |
| `11_annotate_proteins_metgenedb`, `11_annotate_proteins_methmm` | 24 | 120 GB |
| `17_build_*`, `18_build_sqlite_db` | | 120 GB |
| `23_flankseq_cluster`, `37_flankseq_cluster_levels` | 16 | 64 GB |

Etap 01 wymaga węzła o dużej pamięci: trzyma indeks MMseqs2 bazy nr.

### Kontrole

Tylko do odczytu, sekundy, niezerowy kod wyjścia przy luce. Uruchamiaj między etapami.

```bash
python3 checks/check_stage_outputs.py         # dowolny etap: czy zostawił wyjście
python3 checks/check_stage_outputs.py 23 23b  # albo wskazane etapy
python3 checks/check_ipg_completeness.py      # po etapie 03
python3 checks/check_nuccore_completeness.py  # po etapie 05
python3 checks/check_parse_consistency.py     # po etapie 06
```

Trzy nazwane kontrole czytają zawartość. `check_stage_outputs.py` pokrywa resztę
płytko: wyjście istnieje i przekracza próg rozmiaru, poniżej którego nie schodzi
żaden prawdziwy przebieg.

### Wznawianie

Etapy pobierające pomijają akcesje już zapisane i można je wysłać ponownie. Etapy
adnotacji dzielone na porcje (11, 16) działają per porcja; jej identyfikator jest
w nazwie logu. Etapy budujące bazy (17, 18, 18b, 31) zapisują wyjście od nowa
i można je powtórzyć.

### Zmiana okna sąsiedztwa

`FLANK_BP` w `config.sh` określa, jak daleko po obu stronach genu mcr sięga jego
sąsiedztwo — 10 kb. Czytają je tak samo ekstrakcja flanków, klastrowanie ortologów
i wycinki dla clinkera, więc locus znaczy to samo na każdym kroku. Zmiana oznacza
ponowne uruchomienie etapu 07 i wszystkiego poniżej.

### Odtworzenie opublikowanych baz

Uruchom etapy 01–37 po kolei, w wersjach podanych wyżej. Etap 25 przelicza każdą
raportowaną liczbę i figurę z gotowych baz.

## Gdzie co powstaje

Wszystko pod `$MGR_ROOT/data`, nic z tego nie trafia do gita.

| ścieżka | rozmiar | charakter |
|------|------|--------|
| `data/assemblies/` | ~214 GB | surowe assembly z NCBI |
| `data/results/` | ~146 GB | wyjścia adnotacji i uliniowień |
| `data/nuccore/` | large | pobrane rekordy GenBank (`gb/`, `gb_coex/`) |
| `data/mmseqs/` | ~1.6 GB | indeksy MMseqs2 i wyniki przeszukań |
| `data/ipg/` | <0.1 GB | tabele IPG surowe i po dedupie |

Per etap:

| etap | zapisuje |
|-------|--------|
| `01` | `data/mmseqs/raw/` wyniki przeszukania nr |
| `03`, `04` | `data/ipg/` tabele IPG surowe i po dedupie |
| `05` | `data/nuccore/gb_coex/` GenBank per kontig, ~288 GB przed kompresją |
| `07` | `data/results/flanks/` region wokół każdego genu mcr |
| `09` | `data/results/genomad/`, `mobsuite/`, `tncomp/` |
| `11`, `16` | `data/results/amrfinder/`, `metgenedb/`, `methmm/`, `eggnog/` |
| `13` | `data/results/AllVs116/mmseqsAllVs116_2.m8` |
| `23`, `37` | `data/results/neighborhoods/flankseq/` białka, metadane, klastrowanie na pięciu poziomach |
| `23b` | `neighborhood_group_map.tsv`, `neighborhood_variant_map.tsv`, `neighborhood_group_reps.tsv` |
| `24`, `35` | `data/results/clinker_groups/`, `clinker_groups_full/` |
| `27` | `data/results/islands/` |
| `34` | grupowanie przeliczone w zakresie obu progów |
| `25` | raportowane liczby i figury |

Drzewo geNomada niesie więcej niż klasę per kontig:
`summary/*_virus_summary.tsv` ma `topology` i `coordinates`, mówiące, czy wywołanie
obejmuje całą sekwencję, czy region; `find_proviruses/*_provirus.tsv` podaje ten
region jako `source_seq`, `start`, `end`, wraz z `integrases` i `in_seq_edge`.

Kopii zapasowej warte są tylko finalne bazy SQLite. Wejścia da się pobrać ponownie.

## Kuracja między pipeline'em a aplikacją

Bazy w postaci opuszczającej etap 25 nie są tym, co serwuje aplikacja. Skrypty
w `curation/` w repozytorium aplikacji uzupełniają loci mcr pominięte przy
złączeniu adnotacji, przebudowują tabelę CDS, wczytują wyspy i grupowanie
sąsiedztw, wyprowadzają rodzaj i gatunek, dołączają cztery poziomy klastrowania
i usuwają potrójne zduplikowanie w wynikach TnComp. Tamto repozytorium
dokumentuje ich kolejność.

## Deduplikacja

Duplikat to ta sama obserwacja biologiczna zapisana dwa razy: podwójna
księgowość RefSeq/INSDC albo rozwinięcie IPG. Ten sam gen w innym izolacie to
klon i zostaje.

Dwie warstwy:

1. **Warstwa IPG** — `jobs/dedup_ipg.py`, etap 04. W obrębie jednego `asm_core`
   (rdzeń numeryczny wspólny dla pary `GCF_`/`GCA_`): gdy to samo locus
   (`start`, `stop`, `strand`) istnieje jako RefSeq i GenBank, zostaje RefSeq;
   to samo locus powtórzone na kontigach WGS jednego assembly zwija się do
   jednego wiersza. Wiersz GenBank znika tylko wtedy, gdy jego bliźniak RefSeq
   jest w tej samej grupie. Inny `asm_core` nigdy nie jest zwijany. Wiersze bez
   assembly przechodzą bez zmian.

2. **Warstwa sekwencji** — `jobs/refactor_transform.py`, etap 18b,
   rozstrzygająca. Jeden kanoniczny wiersz na sekwencję białka i rdzeń
   nukleotydowy, z preferencją RefSeq genomic, potem INSDC, potem RefSeqGene.
   Zwinięte akcesje zostają jako odsyłacz JSON.

## Układ repozytorium

```
config.sh        ścieżki i poświadczenia; każdy etap je źródłuje
.env.example     skopiuj do .env (w .gitignore) i wypełnij
pipeline/        numerowane skrypty SLURM, uruchamiane z katalogu głównego
jobs/            Python wywoływany przez etapy
checks/          kontrole kompletności, tylko do odczytu
docs/            figura pipeline'u, tabela przeglądu progów
archive/         skrypty zastąpione, trzymane dla proweniencji
utils/           pomocnicze skrypty i figury
```

## Cytowanie

`CITATIONS.md` wymienia każde narzędzie z wersją i publikacją źródłową. Cytuj
narzędzia obok tej pracy.

## Licencja

Kod: MIT, patrz `LICENSE`. Dane, które powstają, nie są nią objęte — pochodzą
z NCBI (nr, RefSeq, GenBank, Identical Protein Groups, BioSample) i z baz
referencyjnych wymienionych wyżej, każda z własnymi warunkami.
