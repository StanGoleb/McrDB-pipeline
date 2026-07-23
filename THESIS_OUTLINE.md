# Konspekt pracy magisterskiej

**Global distribution and conservation of the genetic context of mobilized colistin
resistance (mcr) genes in bacterial genomes**

Tytuł ma dwa filary i tak powinna być zbudowana praca: **(1) globalne rozmieszczenie**
i **(2) konserwacja kontekstu genetycznego**. Wszystko poniżej jest podpięte pod
konkretne figury z `docs/figures/` i liczby z `SUMMARY.md`.

---

## 1. Introduction

1.1 **Kolistyna jako antybiotyk ostatniej szansy** — powrót do użycia wobec MDR,
   stosowanie w hodowli.
1.2 **Geny mcr** — odkrycie mcr-1 (2015), obecnie 11 rodzin, mechanizm (transferaza
   fosfoetanoloaminy modyfikująca lipid A), mobilność.
1.3 **Nadzór nad AMR i istniejące zasoby** — CARD, AMRFinderPlus, RefGene catalog:
   skupione na potwierdzonych wariantach klinicznych, opisują **gen**, nie jego
   **kontekst**. Tu wchodzi przeglądówka Miłobędzkiej i Dziewita o biomonitoringu.
1.4 **Dlaczego kontekst genomowy ma znaczenie** — typ replikonu, elementy mobilne,
   geny współmobilizowane; to one decydują o potencjale rozprzestrzeniania i o ocenie
   ryzyka wariantu.
1.5 **MCRDb** jako punkt wyjścia i luka, którą ta praca zamyka.

## 2. Aims

1. Wykrycie i opisanie **nieadnotowanych kandydatów mcr** w publicznych genomach,
   z ustaleniem **progów podobieństwa**.
2. Systematyczna charakterystyka **kontekstu genomowego** mcr: geny sąsiadujące,
   elementy mobilne, typ replikonu, geny współwystępujące.
3. Ocena, **na ile ten kontekst jest konserwowany** i co z tego wynika dla ryzyka.
4. Udostępnienie wyników jako **zasobu** (baza + aplikacja).

## 3. Materials and Methods

| Podrozdział | Treść | Etapy pipeline |
|---|---|---|
| 3.1 Pozyskanie sekwencji | wyszukiwanie MMseqs2, pobranie białek i IPG, deduplikacja | `01`–`04` |
| 3.2 Genomy i kontigi | pobranie nuccore, parsowanie CDS, metadane kontigów | `05`–`08` |
| 3.3 Klasyfikacja | AllVs116 MMseqs2, przypisanie najbliższej referencji, **progi podobieństwa** | `13`, `14` |
| 3.4 Adnotacja funkcjonalna | AMRFinderPlus, MetHMM, MetGeneDB, geNomad, MOB-suite, transpozony | `09`, `11`, `16` |
| 3.5 Kontekst genomowy | ekstrakcja białek flankujących, klastrowanie ortologów, grupowanie otoczeń, clinker | `23`, `23b`, `24` |
| 3.6 Kontrola jakości | korekta progu MetHMM, poziomy jakości wywołań ARG | — |
| 3.7 Baza i aplikacja | SQLite, aplikacja webowa | `17`, `18` |

> Podrozdział 3.6 warto napisać osobno i uczciwie: **etap coex MetHMM działał bez progu
> E-value**, co zawyżało wywołania oporności na metale o 26% (7 047 086 → 5 193 880).
> To pokazuje, że dane były weryfikowane, a nie przyjęte na wiarę. Analogicznie ARG:
> 91,5% wywołań już spełnia 95% identyczności i 95% pokrycia, więc korekty nie
> wymagały.

## 4. Results

### 4.1 Skład zbioru — kto, gdzie, kiedy
`fig01` rodziny · `fig05` lata · `fig06` kraje · `fig07` gospodarze

29 687 rekordów, 1 055 organizmów, 118 krajów. Dominują mcr-1 (12 342) i mcr-9
(10 010). Próbkowanie skrajnie nierówne: Chiny 8 017, USA 5 701. **To trzeba od razu
nazwać obciążeniem wysiłku sekwencyjnego**, żeby nie czytać go jako biologii.

### 4.2 Klasyfikacja i progi podobieństwa; kandydaci nieadnotowani
`fig16` rozkład identyczności · `fig17` progi per rodzina

To jest rozdział, w którym praca odpowiada na cel 1, i ma mocną, negatywną tezę
metodyczną wartą osobnego akapitu.

**Klasyfikacja przez najlepsze trafienie działa i jest zwalidowana.** Dla 27 366
z 27 367 rekordów adnotowanych najbliższa z 116 referencji należy do **tej samej
rodziny**, którą podał deponent (99,996% zgodności). Jeden rekord odstaje. Przypisania
rodziny nie trzeba więc podpierać żadnym progiem.

**Pojedynczy globalny próg jest niemożliwy, i można to udowodnić.** Najluźniejsza
rodzina wewnętrznie (mcr-3: jej referencje schodzą do 88,8%) jest **luźniejsza** niż
najciaśniejsza para różnych rodzin (mcr-9 vs mcr-11: 92,9%). Przedziały nakładają się
o 4,1 pp. Każde cięcie utrzymujące mcr-3 w całości scala mcr-9 z mcr-11, i odwrotnie.
Potwierdza to obserwację z licencjatu, że progi nadawania numerów alleli nie są ściśle
zdefiniowane, ale podaje jej twardą, liczbową postać.

**Winowajcą jest mcr-3.** Realne rekordy tej rodziny schodzą do 82,8%, a **1 783 z 3 263
(55%) leżą poniżej 95%** i 1 432 poniżej 90%. Żadna inna rodzina nie schodzi poniżej
około 93%. Próg 95% odrzuciłby więc ponad połowę autentycznej rodziny mcr-3. To zgadza
się z licencjatem, gdzie mcr-3 miał najniższą średnią identyczność i 42 podwarianty,
z mcr-3.17 jako skrajnym odstającym.

**Rozwiązanie: jeden próg na rodzinę**, wyznaczony z obserwowanego rozrzutu realnych
rekordów, ale nigdy niżej niż podobieństwo tej rodziny do najbliższej obcej rodziny
(co gwarantuje brak kolizji międzyrodzinowych):

| rodzina | próg | rodzina | próg | rodzina | próg |
|---|---|---|---|---|---|
| mcr-1 | 92,0% | mcr-10 | 94,2% | mcr-11 | 99,5% |
| mcr-9 | 95,4% | mcr-8 | 92,5% | mcr-7 | 80,5% |
| mcr-3 | 82,3% | mcr-5 | 95,6% | mcr-6 | 99,5% |
| mcr-2 | 94,4% | mcr-4 | 95,7% | | |

Zastosowane do 2 320 kandydatów nieadnotowanych: **178 mieści się w progu istniejącej
rodziny** (mcr-7: 61, mcr-9: 33, mcr-1: 32, mcr-10: 30, mcr-3: 19), a **2 142 leży
poniżej każdego progu i pozostaje kandydatami na warianty nowe**.

Zastrzeżenia do zaraportowania: progi dla mcr-6 (n=2), mcr-7 (n=3) i mcr-11 (n=21)
opierają się na kilku rekordach i są niepewne, co widać po 61 przypisaniach do mcr-7.
Ponadto licencjat operował na **identyczności nukleotydowej** (blastn, `-perc_identity 60`,
`-qcov_hsp_perc 75`), a ta praca na **białkowej**, więc progów nie da się przenieść
wprost między pracami.

### 4.2b Czym są kandydaci: odzyskana pula progenitorowa
`fig18` krajobraz klastrów kandydatów

2 142 kandydatów poniżej progów **nie jest szumem**. Sklastrowane przy 80% identyczności
tworzą **56 klastrów, w tym tylko 9 singletonów**, a cztery największe obejmują 78%
wszystkich rekordów. Co więcej, klastry odtwarzają — niezależnie i wyłącznie z naszych
danych — **znaną pulę progenitorową mcr**:

| klaster(y) | n | najbliższa rodzina | organizm | odpowiada |
|---|---|---|---|---|
| 1 | 815 | mcr-7 (73–78%) | *Aeromonas veronii* | rezerwuar *Aeromonas* dla mcr-3/mcr-7 |
| 2, 3, 10 | 652 | mcr-4 (65–84%) | *Shewanella* spp. | NMCR-1 z *Shewanella*, progenitor MCR-4 |
| 4, 8 | 270 | mcr-6 (62–68%) | *Moraxella*, *Faucicola osloensis* | ICR-Mo z *Moraxella osloensis*, progenitor mcr-1/2/6 |
| 6, 9 | 73 | mcr-3 (75–77%) | *Aeromonas caviae*, *A. enteropelogenes* | rezerwuar *Aeromonas* dla mcr-3 |
| 7, 11 | 60 | mcr-8 (68–74%) | *Pectobacterium*, ***Kosakonia*** | NMCR-2 z *Kosakonia*, progenitor MCR-8 |

To są dokładnie te progenitory, które literatura przypisuje poszczególnym rodzinom, a
my dochodzimy do nich bez żadnej wiedzy uprzedniej, samym progiem i klastrowaniem. Jest
to jednocześnie **niezależna walidacja całego podejścia** i mechanistyczne wyjaśnienie
wyniku z 4.4: pula nieprzypisana jest chromosomalna, bo **jest rezerwuarem, a nie
efektem mobilizacji**. Ogółem **93% kandydatów siedzi na chromosomie**, 6,5% na
plazmidach, 0,4% w kontigach wirusowych.

**Wyjątki są tym, co liczy się dla oceny ryzyka.** Trzy klastry (105 rekordów) są
przeważnie plazmidowe:

| n | najbliższa | identyczność | % plazmid | organizm |
|---|---|---|---|---|
| 47 | mcr-10 | **83,5–91,4%** | 77% | *Cronobacter turicensis*, *Buttiauxella* |
| 40 | mcr-8 | 67,9–73,1% | 80% | *Pectobacterium* (patogen roślin) |
| 18 | mcr-8 | 70,5–70,7% | 100% | *Atlantibacter hermannii* |

Pierwszy z nich jest najmocniejszym pojedynczym kandydatem na **nowy, faktycznie
zmobilizowany wariant mcr**: najwyższa identyczność do nazwanej rodziny w całym zbiorze
kandydatów, a przy tym nośnik plazmidowy. To jest konkretny obiekt do oceny ryzyka,
o którą prosi opis pracy.

### 4.3 Pokrewieństwo rodzin
`fig03` family × family · `fig04` subfamily × subfamily

Macierz odtwarza znaną strukturę: klad mcr-1/2/6 (80–88%), klad mcr-9/10/11 (83–93%),
mcr-3 z mcr-7 na 70%, pary niespokrewnione 33–39%.

### 4.4 Lokalizacja genomowa — kluczowy wynik
`fig10` lokalizacja wg rodziny · `fig02` długość kontigów

| rodzina | % plazmid | n |
|---|---|---|
| mcr-10 | 99,9 | 1 164 |
| mcr-9 | 97,5 | 11 648 |
| mcr-1 | 87,6 | 15 235 |
| mcr-3 | 55,2 | 3 774 |
| **nieprzypisane** | **14,2** | 1 604 |

Rodziny różnią się **fundamentalnie** sposobem lokalizacji, a warianty rozbieżne siedzą
w 86% na chromosomie. Czyta się to jako chromosomalną pulę progenitorową, z której
zmobilizowane zostały pojedyncze linie.

### 4.5 Replikony i potencjał koniugacyjny
`fig11` typy replikonów

IncI2 (3 187), IncX4 (2 856), IncHI2A (2 024) — czyli klasyka nośników mcr. Typowanie
udało się dla 11 120 z 34 926 kontigów, co trzeba zaraportować jako podzbiór.
`mob_predicted_mobility` jest puste w całości, więc mobilność szacujemy z adnotacji CDS:
**8 731 kontigów mcr (28%)** ma marker koniugacji — conjugal transfer (7 408),
relaxase/mobilization (6 791), **type IV secretion (2 688)**, pilus (2 334). To jest
miejsce na dyskusję z pracą o roli T4SS w koniugacji IncI2.

### 4.6 Współwystępujące oporności — koselekcja
`fig12` ARG · `fig13` metale

Najczęstsi sąsiedzi mcr to **sul1 (1 543) i qacEΔ1 (1 351)**, czyli konserwowany
segment 3' integronu klasy 1, dalej blaTEM-1 (1 037), aminoglikozydowe, blaSHV-12.
Po stronie metali dominuje **operon ter** (terC 5 019, terD, terA, terZ, terB),
typowy dla IncHI2. Wniosek: mcr utrzymuje się na kasetach z innymi opornościami, więc
presja selekcyjna nie musi pochodzić od kolistyny.

### 4.7 Elementy mobilne w otoczeniu
`fig15`

13 233 z 31 096 kontigów mcr (43%) ma transpozazę w promieniu 25 kb. Najczęstsze:
IS5 (4 843), IS6/IS26 (4 552), IS3 (4 029), IS481 (1 378).

### 4.8 Konserwacja kontekstu — sedno tytułu
`fig08` rozkład wielkości grup + figury clinkera per grupa

Klastrowanie białek flankujących **po sekwencji** (240 105 białek → 11 782 grup
ortologów) redukuje 29 tys. loci do **4 703 układów** i **1 185 grup podobieństwa**.
511 grup ma więcej niż jeden wariant i to one są informatywne: rdzeń kontekstu jest
konserwowany, a warianty różnią się **którym elementem IS** są oflankowane. Przykład
największej grupy: konserwowane `mcr-9 + wbuC` z wymiennym IS3 / IS5 / IS5-IS1182 /
IS26.

### 4.9 Dynamika czasowa
`fig14`

### 4.10 Zasób: baza i aplikacja
Tabela białek z filtrami i wyszukiwaniem, widok genomu z mapą genów, porównanie
otoczeń, wyszukiwanie sekwencji MMseqs2, pobieranie (SQLite, CSV, FASTA).

## 5. Discussion

- **Chromosomalne progenitory a linie zmobilizowane** — 4.4 jako główna oś.
- **Koselekcja** — integron klasy 1 i operon ter (4.6); implikacja: ograniczenie
  kolistyny nie wystarczy.
- **Rozprzestrzenianie napędzane replikonem** — IncI2/IncX4/IncHI2 i T4SS (4.5),
  konfrontacja z literaturą.
- **Konserwacja kontekstu a ocena ryzyka** — wariant w konserwowanym, mobilnym
  kontekście z markerem koniugacji to inny profil ryzyka niż wariant chromosomalny.
- **Obciążenie próbkowania** — 4.1.
- **Ograniczenia** — 1 663 rekordy bez assembly, 31 assembly nie do pobrania, typowanie
  replikonów dla 1/3, grupowanie otoczeń jako przybliżenie.

## 6. Conclusions

## 7. Future work
- **MetaGraph** — przeszukanie petabajtowych metagenomów naszymi sekwencjami mcr;
  rozszerza „globalne rozmieszczenie" poza genomy złożone.
- Kontekst **niekodujący** (opis oficjalny o nim wspomina, my zrobiliśmy geny).
- Dokończenie ręcznej kuratelli metadanych źródła.

---

## Co jeszcze zostało do policzenia

| | status |
|---|---|
| **Progi podobieństwa** per rodzina + dowód, że globalny próg jest niemożliwy | **zrobione** (`fig17`, `family_thresholds.json`) |
| Charakterystyka **2 142 kandydatów**: klastry, progenitory, lokalizacja | **zrobione** (`fig18`, sekcja 4.2b) |
| Kontekst genomowy trzech klastrów plazmidowych (co jeszcze wiozą, jakie IS) | naturalny następny krok |
| Walidacja odtworzenia bazy z licencjatu | potrzebny Supplementary File 1 z licencjatu (tabela 6 307 rekordów z akcesjami) |
| Analiza **T4SS / koniugacji** jako osobna figura | dane są, figura do dorobienia |
| **MetaGraph** | do rozważenia |
| Kontekst niekodujący | do rozważenia |
