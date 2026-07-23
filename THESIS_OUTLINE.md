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

### 4.2 Klasyfikacja i próg podobieństwa; kandydaci nieadnotowani
`fig16`

Rozkład identyczności do najbliższej referencji jest **wyraźnie dwumodalny**:
adnotowane średnio 99,0% (25 933 z 27 367 powyżej 90%), nieadnotowane średnio 74,1%
(1 777 z 2 320 poniżej 80%). To jest empiryczna podstawa progu. **Do dokończenia:**
formalne wyznaczenie progu co 0,5% i walidacja, że przy 100% odtwarza się baza
z licencjatu.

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
| Charakterystyka **2 320 kandydatów nieadnotowanych** (czy tworzą spójne nowe grupy) | **do zrobienia — rdzeń celu 1** |
| Formalny **próg co 0,5%** + walidacja odtworzenia bazy z licencjatu | do zrobienia, potrzebny zbiór z licencjatu |
| Analiza **T4SS / koniugacji** jako osobna figura | dane są, figura do dorobienia |
| **MetaGraph** | do rozważenia |
| Kontekst niekodujący | do rozważenia |
