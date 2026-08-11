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
>
> Dochodzi do tego **niezależna weryfikacja wywołań geNomad białkami replikacyjnymi**
> (`fig20`), o którą prosiła sekcja „Future perspectives" licencjatu. Kontigi
> zaklasyfikowane jako plazmid mają białko inicjujące replikację w **25,7%**
> przypadków, wobec **6,2%** dla chromosomowych, czyli **4,1-krotne wzbogacenie** —
> klasyfikacja niesie realny sygnał. Potwierdzenie obejmuje jednak tylko jedną czwartą
> wywołań, bo mediana kontiga plazmidowego to 12 033 bp, czyli fragment, na którym gen
> replikacyjny często po prostu nie leży. Ujawnia się też wąska, ale istotna klasa
> błędów: **156 „plazmidów" przekracza 3 Mb**, czyli są chromosomami. To właśnie one
> zafałszowały klaster *Pectobacterium* z 4.2b, a poprawką jest zwykły filtr długości.
> W drugą stronę: 75 „chromosomów" poniżej 500 kb ma białko replikacyjne i mogą być
> nierozpoznanymi plazmidami.

## 4. Results

### 4.1 Skład zbioru — kto, gdzie, kiedy
`fig01` rodziny · `fig05` lata · `fig06` kraje · `fig07` gospodarze

29 687 rekordów, 1 055 organizmów, 118 krajów. Dominują mcr-1 (12 342) i mcr-9
(10 010). Próbkowanie skrajnie nierówne: Chiny 8 017, USA 5 701. **To trzeba od razu
nazwać obciążeniem wysiłku sekwencyjnego**, żeby nie czytać go jako biologii.

### 4.1b Taksonomia gospodarzy
`fig23`

Licencjat poświęcał gospodarzom osobny rozdział, więc odtwarzamy go na pełnym zbiorze,
z jednym istotnym przesunięciem. mcr rozkłada się na **68 rodzajach bakterii**, ale jest
skupiony: *Escherichia* (41,2%), *Salmonella* (17,6%), *Enterobacter* (15,6%),
*Klebsiella* (5,1%) i inne Enterobacteriaceae dają łącznie **84,4%**, czyli rodziny
o największym znaczeniu klinicznym.

Nowość wobec licencjatu: **udział rodzajów środowiskowych wyraźnie wzrósł**, bo zbiór
zawiera teraz kandydatów nieadnotowanych. *Aeromonas* skoczyło z wartości marginalnej do
**11,1% (3 292 rekordy)**, a razem z *Shewanella* (2,4%) i *Moraxella* (0,8%) rodzaje
rezerwuarowe stanowią **15,6%** zbioru. To nie jest osobny wynik, tylko widok z 4.2b od
strony gospodarza: te same linie, które klastrowanie sekwencji wskazało jako pulę
progenitorową, tu pojawiają się jako rezerwuar taksonomiczny. Dwie niezależne analizy
zbiegają się na tym samym wniosku.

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
efektem mobilizacji**. Licząc na poziomie kontiga niosącego dane białko, **94,4%
kandydatów siedzi na chromosomie**, 5,2% na plazmidach i 0,4% w kontigach wirusowych.

**Wyjątki są tym, co liczy się dla oceny ryzyka**, ale wymagają ostrożności. Lokalizację
liczymy **na poziomie kontiga niosącego dane białko** (`src_nucleotide_accession`),
nie na poziomie assembly; powiązanie udało się dla 2 142 z 2 142 kandydatów. Trzy
klastry są przeważnie plazmidowe:

| n | najbliższa | identyczność | % plazmid | mediana długości | replikon | ARG na tym replikonie |
|---|---|---|---|---|---|---|
| 47 | mcr-10 | **83,5–91,4%** | 70% | 36 882 bp | **IncFIB** (12/33) | **brak** |
| 40 | mcr-8 | 67,9–73,1% | 80% | **4 862 913 bp** | nietypowany | vat, fos |
| 18 | mcr-8 | 70,5–70,7% | 100% | 85 476 bp | nietypowany | vat, catA1 |

Wnioski, każdy z zastrzeżeniem:

- **Klaster *Cronobacter* / mcr-10** jest jedynym, który wygląda na realny plazmid:
  sensowna wielkość (~37 kb), typowalny replikon IncFIB i najwyższa identyczność do
  nazwanej rodziny w całym zbiorze kandydatów. Ale **nie wiezie ze sobą żadnego ARG**,
  a wykryte geny metaliczne to transportery żelaza i cynku, czyli funkcje
  gospodarskie, nie operony oporności. To zmobilizowany gen mcr-podobny **bez kasety
  oporności**, więc nie jest to profil ryzyka MDR.
- **Klaster *Pectobacterium* należy odrzucić.** Mediana „plazmidu" wynosi **4,86 Mb**,
  czyli rozmiar chromosomu. To niemal na pewno **błędna klasyfikacja geNomad** na
  dużych kontigach chromosomowych u taksonów spoza Enterobacteriaceae. Warto zgłosić
  jako osobne spostrzeżenie kontroli jakości.
- **Klaster *Atlantibacter*** ma wiarygodną wielkość plazmidu (85 kb) i niesie
  **realną oporność na metale**: operon `ter` (14/18) i reduktazę rtęci (14/18), czyli
  sygnaturę typową dla IncHI2. Replikonu nie udało się otypować.

**Czego nie wiemy i dlaczego.** Kontekstu IS i markerów koniugacji dla tych klastrów
**nie da się obecnie ocenić**: dane CDS pokrywają 0 z 33, 5 z 32 i 0 z 18 kontigów,
wobec 89% pokrycia dla głównego zbioru mcr. Wcześniejszy odczyt „zero transpozaz"
byłby odczytaniem pustki jako dowodu. Domknięcie tego pytania wymaga pobrania rekordów
GenBank dla tych konkretnych kontigów i przepuszczenia ich przez etap `06`, co jest
konkretnym, wąskim zadaniem dla pipeline'u.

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
relaxase/mobilization (6 791), **type IV secretion (2 688)**, pilus (2 334).

Rozkład tych markerów sam się waliduje: niesie je **32,1% kontigów plazmidowych wobec
1,3% chromosomowych**, czyli 25-krotne wzbogacenie. A rozbicie na typy replikonów
(`fig21`) daje bezpośredni punkt styku z pracą o roli T4SS w koniugacji IncI2:

| replikon | % z maszynerią koniugacyjną | n |
|---|---|---|
| **IncI2** | **95%** | 3 187 |
| IncP | 74% | 272 |
| IncX4 | 68% | 2 856 |
| rep_cluster_1088 | 41% | 525 |
| IncHI2A | 26% | 1 898 |
| IncHI1B | 4% | 158 |

IncI2, dominujący epidemiczny nośnik mcr, jest praktycznie zawsze wyposażony
w maszynerię przenoszenia, podczas gdy IncHI2A, mimo że liczny, w większości nie.
To rozróżnia replikony **zdolne do samodzielnego transferu** od tych, które wymagają
pomocy, i jest bezpośrednio użyteczne przy ocenie ryzyka wariantu.

### 4.6 Współwystępujące oporności — koselekcja
`fig12` ARG · `fig13` metale · `fig19` odległość

Najczęstsi sąsiedzi mcr to **sul1 (1 543) i qacEΔ1 (1 351)**, czyli konserwowany
segment 3' integronu klasy 1, dalej blaTEM-1 (1 037), aminoglikozydowe, blaSHV-12.
Po stronie metali dominuje **operon ter** (terC 5 019, terD, terA, terZ, terB),
typowy dla IncHI2. Wniosek: mcr utrzymuje się na kasetach z innymi opornościami, więc
presja selekcyjna nie musi pochodzić od kolistyny.

**Samo współwystępowanie na kontigu nic nie dowodzi**, i licencjat słusznie wskazał to
jako brak. Policzyliśmy więc odległość od każdego genu mcr do najbliższego ARG
i najbliższego genu metalicznego. **Wynik jest negatywny i tak trzeba go zaraportować.**

Surowych odległości **nie wolno porównywać** ani między klasami genów, ani między
plazmidem a chromosomem, bo obie osie są obciążone:

- genów metalicznych jest na kontigach mcr **9,2× więcej** niż ARG (270 935 wobec
  29 460), więc najbliższy gen metaliczny jest bliżej **trywialnie**, z samej gęstości;
- kontigi plazmidowe są **6,8× krótsze** od chromosomowych (mediana 12 033 wobec
  81 774 bp), więc na plazmidzie wszystko jest bliżej, niezależnie od biologii.

Po zestawieniu z modelem losowym o **tej samej liczbie genów na tym samym kontigu**
(`fig19`) stosunki obserwacja/losowo wynoszą 1,68 (ARG, plazmid), 0,87 (ARG, chromosom),
0,82 (metale, plazmid) i 1,97 (metale, chromosom). Wszystkie leżą blisko jedności.
Co więcej, sama różnica plazmid–chromosom dla ARG, która surowo wynosi 17,6×, pod
modelem losowym wynosi **34×**, czyli obserwowany kontrast jest **słabszy** niż
oczekiwany z samej długości kontiga.

**Wniosek: nie ma dowodu, że geny oporności skupiają się wokół mcr ponad to, co
tłumaczy długość kontiga i gęstość genów.** Argument o koselekcji musi się więc opierać
na **współwystępowaniu** (które geny w ogóle podróżują razem), a nie na sąsiedztwie.
Zastrzeżenie do zastrzeżenia: model losowy rozrzuca geny równomiernie, a w realnych
genomach geny są skupione, więc te liczby należy czytać jako „proste wyjaśnienie
wystarcza", a nie jako „geny oporności unikają mcr".

Jedna obserwacja to jednak przeżywa, bo jest porównaniem wewnątrz klasy i warunkowym.
**Ranking bezpośrednich sąsiadów różni się od rankingu współwystępowania.** Najbliżej
mcr w promieniu 10 kb stoją **blaCTX-M-9 (367), aph(6)-Id (245), kolejny gen mcr (180),
bleO (166) i blaTEM-1 (73)**, natomiast `sul1` i `qacEΔ1`, które dominują w zestawieniu
współwystępowania, **sąsiadami nie są** — leżą gdzie indziej na tym samym replikonie.
Integron klasy 1 jest więc częstym współpasażerem, ale w bezpośrednim sąsiedztwie mcr
częściej stoi ESBL.

### 4.7 Elementy mobilne w otoczeniu
`fig15`

13 233 z 31 096 kontigów mcr (43%) ma transpozazę w promieniu 25 kb. Najczęstsze:
IS5 (4 843), IS6/IS26 (4 552), IS3 (4 029), IS481 (1 378).

### 4.7b Kontekst niekodujący
`fig22`

Opis pracy wymienia „neighboring genes **and non-coding sequences**", więc mierzymy też
przestrzeń międzygenową. Kluczowa jest tu **kontrola wewnętrzna**: przerwy sąsiadujące
z mcr porównujemy z pozostałymi przerwami **na tym samym kontigu**, dzięki czemu długość
kontiga, gęstość genów i jakość adnotacji same się znoszą.

| lokalizacja | przy mcr | gdzie indziej | stosunek |
|---|---|---|---|
| plazmid | 97 bp | 86 bp | 1,13× |
| chromosom | 195 bp | 104 bp | **1,88×** |

Na chromosomie mcr leży w niemal **dwukrotnie obszerniejszym** otoczeniu niekodującym
niż przeciętny gen na tym samym kontigu, natomiast na plazmidzie efekt jest znikomy.
Czyta się to spójnie z resztą pracy: na plazmidzie mcr jest elementem **zwartej kasety**
upakowanej tak samo gęsto jak reszta replikonu, na chromosomie siedzi w luźniejszym,
mniej zintegrowanym rejonie. Duże regiony niekodujące (≥500 bp) bezpośrednio przy mcr
występują natomiast częściej na plazmidach (3,4% wobec 1,8%).

Zastrzeżenie: przerwy liczymy z różnic współrzędnych CDS, więc wynik zależy od jakości
adnotacji, a geny nachodzące na siebie są pomijane.

### 4.8 Konserwacja kontekstu — sedno tytułu
`fig08` rozkład wielkości grup + figury clinkera per grupa

Klastrowanie białek flankujących **po sekwencji** (240 105 białek → 11 782 grup
ortologów) redukuje 29 tys. loci do **4 703 układów** i **1 185 grup podobieństwa**.
511 grup ma więcej niż jeden wariant i to one są informatywne: rdzeń kontekstu jest
konserwowany, a warianty różnią się **którym elementem IS** są oflankowane. Przykład
największej grupy: konserwowane `mcr-9 + wbuC` z wymiennym IS3 / IS5 / IS5-IS1182 /
IS26.

### 4.8b Wzbogacenie metadanych z BioSample
`fig24`

Licencjat wskazywał pobranie pełnych rekordów **BioSample** jako pracę do wykonania.
Zrobione: dla wszystkich 19 321 assembly pobrano atrybuty BioSample przez NCBI
`datasets`. Pokrycie jest wysokie: **host 18 393, geografia 19 042, data zbioru
19 001**, a przede wszystkim pojawiają się pola, których wcześniej **w ogóle nie
mieliśmy**:

- **`lat_lon` dla 10 867 assembly** — współrzędne punktowe, umożliwiające mapę
  o rozdzielczości pojedynczej próbki zamiast choropletu krajowego;
- **`host_disease` dla 6 700 assembly** — konkretna jednostka chorobowa.

To rozbija zgrubny pięciopodział środowisk z licencjatu na realną szczegółowość
kliniczną (`fig24`). Miejsca izolacji to **kał/stolec (3 511), mocz (953), krew (768),
drogi oddechowe (424)**, a jednostki chorobowe to **biegunka (342), ZUM (142),
bakteriemia (89), salmonelloza (62)** oraz, co ważne, próbki od nosicieli **zdrowych
(74) i bezobjawowych (68)**. Ten poziom szczegółu pozwala odróżnić mcr z aktywnego
zakażenia od nosicielstwa, czego pięć zgrubnych grup nie umożliwiało.

Zastrzeżenie: pola BioSample są deponowane swobodnym tekstem, więc wymagają normalizacji
(np. „feces"/„stool"/„fecal" scalono ręcznie), a część wpisów to `missing`/`N/A`.

### 4.9 Dynamika czasowa
`fig05` lata zbioru · `fig14` lata wg rodziny

**Najpierw ostrzeżenie metodyczne, bez którego ta sekcja jest bezwartościowa.** Daty
zbioru są częściowo niewiarygodne: w bazie jest rekord datowany na **1905**, a lata
1980–1999 mają podejrzanie równe 10–30 rekordów rocznie, co jest sygnaturą dat
domyślnych. Część wczesnych dat jest jednak autentyczna i pochodzi z **kolekcji
szczepów** (np. *Aeromonas salmonicida* z 1953 i 1968 z Wielkiej Brytanii i Norwegii).
Dlatego **nie wolno opierać wniosków na minimum**; poniżej używamy 5. percentyla.

**Wykrycie spóźnia się za obiegiem o lata.** Zestawiając 5. percentyl daty zbioru
z datą opisania rodziny: mcr-1 osiąga 5% rekordów już w **2012**, a opisano go w 2015;
mcr-9 w **2007**, a opisano w 2019; mcr-8 w **2015**, opisano w 2018. Geny krążyły
w próbkach na długo przed nazwaniem, co jest bezpośrednim argumentem za nadzorem
opartym na sekwencjach, a nie na liście znanych wariantów. Szczyt próbkowania dla
mcr-1 i mcr-9 przypada na **2019**.

Osobno wzmacnia to wynik z 4.2b: chromosomalne rekordy *Aeromonas* niosące geny
mcr-3-podobne pochodzą ze szczepów kolekcyjnych sprzed dekad. Rezerwuar był obecny
na długo przed mobilizacją, i dochodzimy do tego dwiema niezależnymi drogami:
klastrowaniem sekwencji i datami zbioru.

**Skład środowisk się przesunął, ale to nie jest zmiana występowania.** Udział próbek
zwierzęcych rośnie z 26,8% (2012) do 41,7% (2020) i 39,8% (2022), a klinicznych spada
z 51,8% do około 34–43%. Kusi, by czytać to przez pryzmat zakazów stosowania kolistyny
w hodowli, ale **to jest skład próbkowania, nie częstość występowania**: jeśli nadzór
przesunął się na fermy, udział zwierzęcy rośnie niezależnie od biologii. Warto to
napisać wprost, bo w literaturze cytowanej w licencjacie ten sam typ liczby bywa
interpretowany jako spadek występowania.

### 4.9b Rozprzestrzenianie czasoprzestrzenne
`fig25`

To jest wynik, którego licencjat nie mógł osiągnąć, bo miał tylko rozdzielczość krajową.
Współrzędne `lat_lon` z BioSample połączone z rokiem zbioru i rodziną dają **mapę
o rozdzielczości pojedynczej próbki**, pokazaną w oknach czasowych, więc widać ruch
linii, a nie statyczną chmurę. Na przykładzie mcr-1 (6 161 rekordów ma komplet
współrzędna+rok+rodzina):

- **2010–2015 (n=930)**: skupienie w Chinach i Azji Południowo-Wschodniej oraz w Europie;
- **2016–2018 (n=1 588)**: wejście do Ameryki Południowej (wyraźny klaster Argentyna/Chile),
  Afryki i szerzej do Ameryki Północnej;
- **2019–2023 (n=888)**: utrzymany zasięg globalny.

Ta sama metoda działa dla dowolnej rodziny lub **podwariantu** (wystarczy zmienić filtr),
więc w pracy można prześledzić konkretną linię, np. porównać ekspansję mcr-1.1 z rzadszym
podwariantem. Punkt-mapa jest też naturalnym elementem aplikacji.

Zastrzeżenie: współrzędne ma 5 233 assembly, więc mapa pokazuje **próbkowaną** część
zbioru; dziedziczy też obciążenie próbkowania z 4.1 (gęstość punktów to gęstość badań,
nie występowania).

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
  replikonów dla 1/3, grupowanie otoczeń jako przybliżenie, niewiarygodna część dat
  zbioru, oraz **błędne klasyfikacje geNomad na dużych kontigach chromosomowych**
  („plazmidy" o medianie 4,86 Mb u *Pectobacterium*), które trzeba filtrować progiem
  długości.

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
| Kontekst genomowy trzech klastrów plazmidowych | **zrobione** (sekcja 4.2b) |
| Dynamika czasowa z oceną wiarygodności dat | **zrobione** (sekcja 4.9) |
| Pobranie GenBank dla kontigów kandydatów (0–20% pokrycia CDS) i etap `06` | jedyna droga do oceny IS/koniugacji u kandydatów |
| Walidacja odtworzenia bazy z licencjatu | potrzebny Supplementary File 1 z licencjatu (tabela 6 307 rekordów z akcesjami) |
| Analiza **T4SS / koniugacji** wg replikonu | **zrobione** (`fig21`, sekcja 4.5) |
| **Odległość** mcr do najbliższego ARG/MRG (obietnica z licencjatu) | **zrobione** (`fig19`, sekcja 4.6) |
| **Weryfikacja geNomad** białkami replikacyjnymi (obietnica z licencjatu) | **zrobione** (`fig20`, sekcja 3.6) |
| Metadane **BioSample** (obietnica z licencjatu) | **zrobione** (`fig24`, sekcja 4.8b): 19 321 assembly, w tym lat_lon i host_disease |
| **Taksonomia gospodarzy** (rozdział 5.5 licencjatu) | **zrobione** (`fig23`, sekcja 4.1b) |
| **Wyspy genomowe** (z notatek) | sprawdzone: brak narzędzia na hpc2 (jest tylko genomad/bakta), wymaga instalacji IslandPath/DIMOB w osobnej sesji |
| Sieć podobieństwa kandydatów w stylu Gephi (z notatek) | **sprawdzone i odrzucone**: klastry są z definicji ≥80% odrębne, a ich wzajemna identyczność ma medianę 43%, więc sieć daje kłębek albo same izolowane węzły. `fig18` pokazuje tę strukturę czytelniej |
| Sekwencje **niekodujące** (z oficjalnego opisu) | **zrobione** (`fig22`, sekcja 4.7b) |
| **MetaGraph** | do rozważenia |
| Kontekst niekodujący | do rozważenia |
