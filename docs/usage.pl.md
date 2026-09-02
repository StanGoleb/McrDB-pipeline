# Uruchamianie

*To jest polska wersja [usage.md](usage.md); oba dokumenty opisują to samo i niosą te
same liczby.*

## Przed pierwszym uruchomieniem

```bash
cp .env.example .env
```

Następnie wypełnij `.env`:

| zmienna | co to jest |
|----------|------------|
| `MGR_ROOT` | katalog główny projektu, w którym znajdą się `data/`, `logs/`, `results/`, `tmp/`, `tools/` |
| `NCBI_API_KEY`, `EDIRECT_EMAIL` | poświadczenia NCBI; bez klucza etapy pobierające są ograniczone do jednej trzeciej przepustowości |
| `CONDA_SH` | plik definiujący funkcję powłoki `conda`, zwykle `<miniconda>/etc/profile.d/conda.sh` |
| `NR_DB`, `AMRFINDER_DB`, `METGENEDB_DB`, `MOBSUITE_DB`, `EGGNOG_DB`, `GENOMAD_DB`, `METHMM_DB` | lokalne kopie zewnętrznych baz referencyjnych; patrz `DATA.md` |
| `TNCOMP_FINDER`, `BLAST_BIN` | ścieżki do `TnComp_finder.py` oraz do katalogu `bin/` BLAST+, który wywołuje AMRFinderPlus |

`.env` jest w `.gitignore` i zawiera prawdziwy klucz API. Nigdy nie wolno go
commitować.

## Uruchomienie etapu

Każdy etap to skrypt wsadowy SLURM i uruchamia się go **z katalogu głównego
repozytorium**:

```bash
sbatch pipeline/01_run_mmseqs.sh
```

Katalog roboczy ma znaczenie. Każdy skrypt robi `source config.sh` ścieżką
względną, pisze do `logs/` względem miejsca uruchomienia i wywołuje
`python3 jobs/...`. Uruchomienie z wnętrza `pipeline/` psuje wszystkie trzy
rzeczy naraz.

Postęp trafia do `logs/<nazwa>_<jobid>.out`, a błędy do odpowiadającego `.err`.

## Kolejność

Numery etapów wyznaczają kolejność. Fazy opisane w README są sekwencyjne;
wewnątrz fazy etapy są niezależne, o ile README nie mówi inaczej — na przykład
cztery etapy `11_annotate_proteins_*` mogą działać równocześnie.

Pełny przebieg od etapu 01 zajmuje kilka dni, w większości na pobieraniach z NCBI
(etapy 02, 03, 05, 26) i na adnotacji białek (etap 11). Etapy pobierające są
ograniczane przez NCBI, a nie przez klaster, więc przydzielenie im większej
liczby rdzeni nie przyspiesza ich.

## Zasoby

Każdy skrypt niesie własne dyrektywy `#SBATCH`. Najcięższe to:

| etap | rdzenie | pamięć |
|-------|------|--------|
| `01_run_mmseqs` | 40 | 500 GB |
| `06_parse_nuccore_coex`, `07_extract_mcr_flanks` | | 120 GB |
| `09_annotate_contigs_genomad`, `09_annotate_contigs_mobsuite` | 24 | 120 GB |
| `11_annotate_proteins_metgenedb`, `11_annotate_proteins_methmm` | 24 | 120 GB |
| `17_build_*`, `18_build_sqlite_db` | | 120 GB |
| `23_flankseq_cluster`, `37_flankseq_cluster_levels` | 16 | 64 GB |

Etap 01 jest tym, który wymaga węzła o dużej pamięci: trzyma indeks MMseqs2 bazy
nr.

## Sprawdzenie etapu przed przejściem dalej

Skrypty w `checks/` są tylko do odczytu, trwają sekundy i kończą się kodem
niezerowym, gdy czegoś brakuje:

```bash
python3 checks/check_stage_outputs.py         # po dowolnym etapie: czy zostawił swoje wyjście
python3 checks/check_stage_outputs.py 23 23b  # albo tylko te etapy, które uruchomiłeś

python3 checks/check_ipg_completeness.py      # po etapie 03
python3 checks/check_nuccore_completeness.py  # po etapie 05
python3 checks/check_parse_consistency.py     # po etapie 06
```

Uruchamianie ich pomiędzy etapami jest tym, co powstrzymuje propagację luki:
rekord brakujący po etapie 03 staje się niewyjaśnioną nieobecnością w finalnej
bazie dwadzieścia etapów później, a wtedy przyczyny już nie widać.

Trzy nazwane kontrole patrzą na zawartość i obejmują trzy etapy. Kontrola wyjść
pokrywa resztę, płytko: pyta, czy wyjście każdego etapu istnieje i czy jest
większe od progu, poniżej którego nie schodzi żaden prawdziwy przebieg. Łapie to
przypadek, którego `set -e` złapać nie może — gdy polecenie kończy się zerem,
nie zapisawszy nic albo zapisawszy plik ucięty. Nie zastępuje przeczytania
liczb, ale trwa sekundy i zamienia cichą lukę w etap, który zawodzi tam, gdzie
się zepsuł.

## Wznowienie przerwanego przebiegu

Etapy pobierające są napisane tak, by dało się je uruchamiać ponownie. Pomijają
akcesje, których wyjście jest już na dysku, więc etap zabity w połowie można
wysłać jeszcze raz i podejmie pracę tam, gdzie stanął, zamiast pobierać
wszystko od nowa.

Etapy adnotacji dzielące wejście na porcje (etap 11, etap 16) działają per
porcja: jeśli jedna zawiedzie, tylko ją trzeba powtórzyć, a jej identyfikator
jest w nazwie pliku logu.

Etapy budujące bazy (17, 18, 18b, 31) zapisują swoje wyjście od zera przy każdym
uruchomieniu i można je po prostu powtórzyć.

## Zmiana okna sąsiedztwa

`FLANK_BP` w `config.sh` określa, jak daleko po obu stronach genu mcr sięga jego
sąsiedztwo, i czytają je tak samo ekstrakcja flanków, klastrowanie ortologów, jak
i wycinki dla clinkera. Zmiana tej wartości oznacza ponowne uruchomienie etapu 07
i wszystkiego poniżej, bo zmieniają się same loci. Jest to celowo jedna wartość:
okno różniące się między krokami sprawiłoby, że liczby z tych kroków nie byłyby
porównywalne.

## Odtworzenie opublikowanych baz

Uruchom etapy od 01 do 37 po kolei, z wersjami podanymi w README i zewnętrznymi
bazami z `DATA.md`. Etap 25 przelicza następnie każdą raportowaną liczbę i każdą
figurę wprost z gotowych baz, co jest sprawdzeniem, że przebieg odtworzył
opublikowany wynik, a nie coś do niego zbliżonego.
