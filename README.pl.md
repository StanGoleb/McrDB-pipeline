# Pipeline McrDB

Odtwarzalny pipeline budujący bazy danych stojące za **MCRDB**, katalogiem genów
mobilnej oporności na kolistynę (*mcr*) wraz z ich kontekstem genomowym.

Zaczyna od referencyjnych prototypów MCR, szuka ich homologów w NCBI, odtwarza
genom, w którym siedzi każdy homolog, adnotuje kontig i geny wokół niego panelem
narzędzi, redukuje wynik do jednego wiersza na rzeczywistą obserwację biologiczną
i zapisuje bazy SQLite, które serwuje aplikacja webowa.

Aplikacja webowa jest w osobnym repozytorium (McrDB-app). Tekst pracy jest
trzymany przy pracy, nie tutaj.

*This is the Polish version of [README.md](README.md); both describe the same
pipeline and carry the same numbers.*

## Co powstaje

| plik | zawartość |
|------|-----------|
| `proteins.sqlite` | jeden wiersz na zdeduplikowany rekord białka mcr, z przypisaniem rodziny i podrodziny, najbliższą referencją, taksonomią gospodarza, geografią i datą pobrania |
| `genomes.sqlite` | kontigi, asemblacje, trafienia adnotacyjne, okienkowa tabela CDS, z której rysowane są mapy genów, grupy sąsiedztw i ich warianty, wyspy genomowe |
| `mmseqs_index.sqlite` | każde dopasowanie każdego rekordu do prototypów referencyjnych, na potrzeby filtrów identyczności i pokrycia |
| `clinker_groups/` | po jednej interaktywnej rycinie porównania loci na grupę sąsiedztw |

`DATA.md` opisuje, gdzie to leży, jak duże są pliki pośrednie i które zewnętrzne
bazy referencyjne trzeba dostarczyć samemu.

## Przegląd etapów

![Pipeline jako graf skierowany](docs/figures/fig27_pipeline.png)

Węzły to etapy, krawędzie to dane, które między nimi przechodzą, a klastry to
fazy opisane niżej. Rysunek odtwarza `python3 utils/make_pipeline_figure.py
docs/figures` po dodaniu albo przesunięciu etapu.

Etapy są ponumerowane i uruchamiane z katalogu głównego repozytorium. Każdy jest
skryptem wsadowym SLURM, który wczytuje `config.sh`, aktywuje swoje środowisko
conda i wywołuje Pythona z `jobs/`. Numer oznacza kolejność, nie graf zależności:
poniższe fazy są sekwencyjne, a etapy wewnątrz fazy są niezależne, o ile nie
napisano inaczej.

### 1. Zbieranie rekordów

| etap | narzędzie | co robi | kluczowe parametry |
|------|-----------|---------|--------------------|
| `01_run_mmseqs` | MMseqs2 | przeszukuje NCBI nr referencyjnymi prototypami MCR | czułość `-s 7.5`, `--min-seq-id 0.4`, `-c 0.7` w trybie pokrycia 1 |
| `02_fetch_proteins` | NCBI eutils | pobiera sekwencję każdego trafienia | |
| `03_fetch_ipg` | NCBI eutils | pobiera Identical Protein Group każdego białka, co wiąże jedno białko z każdym genomem, który je niesie | |
| `04_dedup_ipg` | | zwija redundancję współrzędnych w obrębie jednej asemblacji | zachowawczo, patrz Deduplikacja niżej |
| `05_fetch_nuccore_coex` | NCBI eutils | pobiera rekord GenBank każdego kontiga nosiciela | |
| `06_parse_nuccore_coex` | Biopython | parsuje z nich metadane kontigów i CDS | |
| `07_extract_mcr_flanks` | | wycina region wokół każdego genu mcr | `FLANK_BP`, po 10 kb z każdej strony |
| `08_annotate_nuccore_meta` | | normalizuje metadane kontiga i źródła | |
| `26_fetch_biosample` | NCBI eutils | dokłada atrybuty BioSample: gospodarz, źródło izolacji, geografia, data pobrania | |

Próg wyszukiwania na etapie 01 jest celowo permisywny. Wyznacza zbiór
kandydatów; przypisanie rodziny następuje później, na etapie 14, względem
prototypów referencyjnych, a nie względem nr.

### 2. Adnotacja kontekstu genomowego

| etap | narzędzie | co robi | kluczowe parametry |
|------|-----------|---------|--------------------|
| `09_annotate_contigs_genomad` | geNomad | chromosom, plazmid albo wirus dla każdego kontiga | `end-to-end`, 24 wątki |
| `09_annotate_contigs_mobsuite` | MOB-suite | typ replikonu, relaksaza, system tworzenia pary koniugacyjnej | |
| `09_annotate_contigs_tncomp` | TnComp_finder | transpozony i sekwencje insercyjne | |
| `10_extract_proteins_from_gb_coex`, `10_split_proteins_coex` | | dzieli białka CDS na paczki po 10 000 | |
| `11_annotate_proteins_amrfinder` | AMRFinderPlus | geny oporności | tryb białkowy `-p` |
| `11_annotate_proteins_metgenedb` | MMseqs2 | geny oporności na metale, przez wyszukiwanie w MetGeneDB | |
| `11_annotate_proteins_methmm` | HMMER `hmmsearch` | profile oporności na metale | `-E 1e-5` |
| `11_annotate_proteins_eggnog` | eggNOG-mapper | ortologia i kategorie funkcjonalne | |
| `16_annotate_coex_*` | | powtarza AMRFinderPlus, MetGeneDB i MetHMM na współwystępujących kontigach tych samych asemblacji | progi identyczne jak na etapie 11 |
| `27_annotate_islands_dimob` | IslandPath-DIMOB | wyspy genomowe na kontigach chromosomowych | |
| `33_parse_eggnog` | | redukuje wyjście eggNOG do pól, które da się złączyć | |

### 3. Klasyfikacja rekordów

| etap | narzędzie | co robi | kluczowe parametry |
|------|-----------|---------|--------------------|
| `12_extract_dedup_seqs` | | zbiera unikalne sekwencje | |
| `13_AllVs116_mmseqs2` | MMseqs2 | dopasowuje każdą unikalną sekwencję do wszystkich 116 prototypów referencyjnych | `--alignment-mode 3`, dopasowanie globalne |
| `14_add_closest_ref_mmseqs` | | zamienia te dopasowania na przypisanie najbliższej referencji | |
| `14_annotate_ipg_dbsource` | | oznacza bazę, z której pochodzi każda akcesja | |
| `15_multicds_assembly_check` | | wypisuje wiersze dzielące asemblację albo akcesję nukleotydową, do przejrzenia ręcznie | nie jest częścią standardowego przebiegu |

Etap 13 używa dopasowania globalnego, bo pytanie brzmi, którym prototypem
sekwencja *jest*, a nie który jej fragment pasuje. Dopasowanie lokalne
pozwoliłoby, żeby konserwatywna domena pociągnęła za sobą przypisanie, którego
całe białko nie potwierdza.

### 4. Budowa baz danych

| etap | co robi |
|------|---------|
| `17_build_protein_database`, `17_build_genome_database` | składa tabele |
| `18b_refactor_proteins` | deduplikacja na poziomie sekwencji, normalizacja gospodarza i daty, stabilne `mcrdb_id` |
| `18_build_sqlite_db`, `18_build_api_files` | zapisuje to, co czyta aplikacja |
| `31_build_contig_cds` | buduje okienkową tabelę CDS, z której rysowane są mapy genów |

### 5. Sąsiedztwa genowe

| etap | narzędzie | co robi | kluczowe parametry |
|------|-----------|---------|--------------------|
| `23_flankseq_cluster` | MMseqs2 `easy-cluster` | klastruje białka flankujące w rodziny genowe po sekwencji | `--min-seq-id 0.5 -c 0.8 --cov-mode 0` |
| `37_flankseq_cluster_levels` | MMseqs2 `easy-cluster` | to samo klastrowanie na czterech poziomach identyczności, żeby oglądający mógł wybrać, jak podobne muszą być dwa geny, by narysować je jako jeden | `--min-seq-id 0.6 / 0.7 / 0.8 / 0.9`, `-c 0.8 --cov-mode 0` |
| `23b_group_neighborhoods` | | redukuje loci do odrębnych układów i grupuje je po wspólnej zawartości rodzin | |
| `24_clinker_groups` | clinker | jedna rycina porównawcza na grupę | do 30 wariantów na rycinę |
| `35_clinker_groups_full` | clinker | ryciny bez ograniczenia dla dwudziestu grup, które etap 24 przycina | |
| `34_flankseq_threshold_sweep` | MMseqs2 | powtarza cały łańcuch dla zakresu obu progów, żeby żadnego nie trzeba było brać na wiarę | `--min-seq-id` od 0,3 do 0,9 |
| `36_bigscape` | BiG-SCAPE | kontrola grupowania metodą niezależną | |

Rodziny genowe są tu definiowane przez sekwencję, a nie przez tekst adnotacji.
Dwa geny opisane jako „IS26 transposase" i „transposase IS26" należą do tej samej
rodziny tylko wtedy, gdy mówią o tym ich sekwencje.

### 6. Analizy dodatkowe

| etap | narzędzie | na jakie pytanie odpowiada |
|------|-----------|----------------------------|
| `22_vcontact` | vConTACT2 | czy kontigi, które geNomad nazywa wirusem, odpowiadają opisanym taksonom fagów |
| `32_vcontact_plasmids` | vConTACT2 | czy mcr jeździ kiedykolwiek na fago-plazmidzie, na co przebieg ograniczony do wirusów nigdy by nie spojrzał |
| `28_fetch_parse_candidate_cds` | | kontekst genowy kandydatów bez przypisanej rodziny |
| `30_parse_gb_missing_cds` | Biopython | CDS dla kontigów mcr, których etap 06 nie czyta |
| `25_summary` | | przelicza od nowa każdą raportowaną liczbę i rycinę prosto z baz |
| `29_compress_gb_archive` | | trzyma archiwum GenBank skompresowane |

Etapy `19`, `20` i `21` to wcześniejsze podejścia do grupowania sąsiedztw,
zachowane dla proweniencji i niebędące częścią przebiegu.

**Gałąź coex.** Etapy oznaczone *coex* obsługują kontigi niosące więcej niż jeden
gen *mcr*. To część standardowego przebiegu, nie opcja.

## Szybki start

```bash
git clone https://github.com/StanGoleb/McrDB-pipeline.git
cd McrDB-pipeline
cp .env.example .env          # potem uzupełnij MGR_ROOT, NCBI_API_KEY, EDIRECT_EMAIL, ścieżki *_DB i CONDA_SH
sbatch pipeline/01_run_mmseqs.sh
```

Każdy etap uruchamiaj **z katalogu głównego repozytorium**, żeby `source
config.sh`, względne ścieżki `logs/` i `python3 jobs/...` się rozwiązywały.

`docs/usage.pl.md` opisuje uruchamianie etapu, zasoby, o które każdy prosi, i
wznawianie przerwanego przebiegu. `docs/output.pl.md` mówi, co każdy etap zapisuje i
gdzie. `CITATIONS.pl.md` wymienia narzędzia z wersjami i publikacjami, `DATA.md`
układ danych i zewnętrzne bazy, a `CHANGELOG.pl.md` co i kiedy się zmieniło.

## Wymagania

SLURM oraz środowiska conda zawierające poniższe. Wersje są tymi, na których
powstały opublikowane wyniki.

| środowisko | oprogramowanie | wersja |
|------------|----------------|--------|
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

Zewnętrzne bazy referencyjne (nr, AMRFinderPlus, MetGeneDB, MOB-suite, eggNOG,
geNomad, MetHMM) nie powstają tutaj i są wskazywane zmiennymi `*_DB` w `.env`.
`DATA.md` je wymienia i mówi, co pobrać.

## Układ repozytorium

```
config.sh        jedyne źródło ścieżek i poświadczeń; każdy etap je wczytuje
.env.example     skopiuj do .env (ignorowany przez git) i uzupełnij
pipeline/        ponumerowane skrypty etapów SLURM, uruchamiane z katalogu głównego
jobs/            Python wywoływany przez etapy
checks/          szybkie kontrole kompletności tylko do odczytu, między etapami
docs/            dokumentacja uruchamiania i wyników
archive/         skrypty zastąpione i eksploracyjne, zachowane dla proweniencji
utils/           jednorazowe pomocniki i skrypty rycin
```

Danych nie ma w git. Patrz `DATA.md`.

## Jedno okno dla całego pipeline'u

To, jak daleko po obu stronach genu mcr liczy się jego sąsiedztwo, jest jedną
wartością, `FLANK_BP` w `config.sh`, ustawioną na 10 kb. Czytają ją tak samo
wycinanie flanków, klastrowanie ortologów i wycinki dla clinkera, więc locus
znaczy to samo na każdym kroku. Dziesięć kilozasad swobodnie mieści transpozon
złożony niosący mcr-1 (ISApl1-mcr-1-pap2-ISApl1, około 2,6 kb) razem z kontekstem
wokół niego i daje medianę dziewięciu genów flankujących na locus.

## Deduplikacja

*Duplikat* to ta sama obserwacja biologiczna zapisana więcej niż raz, co w
praktyce oznacza podwójną księgowość NCBI (RefSeq i INSDC) albo rozwinięcie IPG.
Ten sam gen w **innym izolacie** to *klon* i zostaje zachowany. To rozróżnienie
ma znaczenie: zwinięcie klonów zaniżyłoby to, jak szeroko gen występuje, a
zachowanie duplikatów zawyżyłoby.

Dwie warstwy, po kolei:

1. **Warstwa IPG**, `jobs/dedup_ipg.py` na etapie 04, zachowawcza. W obrębie
   jednej fizycznej asemblacji (`asm_core`, liczbowy rdzeń wspólny dla pary
   `GCF_`/`GCA_`): gdy to samo locus istnieje i jako RefSeq, i jako GenBank,
   zostaje RefSeq; to samo locus powtórzone na kontigach WGS jednej asemblacji
   zwija się do jednego wiersza. Wiersz GenBank jest odrzucany wyłącznie wtedy,
   gdy obecny jest jego bliźniak RefSeq, więc żaden gen nigdy nie ginie. Inny
   `asm_core` to inny izolat i nigdy nie jest zwijany. Wiersze bez asemblacji
   przechodzą nietknięte.

2. **Warstwa sekwencyjna**, `jobs/refactor_transform.py` na etapie 18b,
   rozstrzygająca. Zwija do jednego wiersza kanonicznego na sekwencję białka i
   rdzeń nukleotydowy, preferując RefSeq genomic, potem INSDC, potem RefSeqGene.
   Każda zwinięta akcesja jest zachowana jako odnośnik JSON, więc nic nie ginie.

## Kontrole

Skrypty w `checks/` są szybkie, tylko do odczytu, i kończą się kodem różnym od
zera, gdy czegoś brakuje, więc przebieg zatrzymuje się na etapie, który się
zepsuł, zamiast wymagać osobnej fazy naprawczej później. Każdy uruchamiaj zaraz
po jego etapie.

## Cytowanie

`CITATIONS.pl.md` wymienia każde narzędzie z wersją i publikacją źródłową. Jeśli
korzystasz z baz, które ten pipeline produkuje, cytuj proszę także narzędzia.

## Licencja

Kod w tym repozytorium jest na licencji MIT, patrz `LICENSE`.

Dane, które powstają, nie są nią objęte. Pochodzą z NCBI (nr, RefSeq, GenBank,
Identical Protein Groups, BioSample) oraz z baz referencyjnych wymienionych w
`DATA.md`, a każda z nich ma własne warunki. Narzędzia cytuj tak, jak podaje
`CITATIONS.pl.md`.
