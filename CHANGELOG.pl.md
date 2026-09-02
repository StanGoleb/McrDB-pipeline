# Changelog

*To jest polska wersja [CHANGELOG.md](CHANGELOG.md); oba dokumenty opisują to samo i niosą te
same liczby.*

Wpisy datowane, najnowsze na górze. Trafia tu wszystko, co zmienia to, co
pipeline produkuje, albo to, co znaczy dana liczba; poprawki sformułowań nie.

## 2026-08-31

### Naprawione

- **Etapy sąsiedztw pracowały na mniejszym zbiorze niż reszta pipeline'u.**
  `jobs/flank_proteins_from_gb.py` lokalizował gen mcr na kontigu wyrażeniem
  regularnym po napisie produktu z GenBanku, ustawionym na etapie 07. Kandydat,
  którego deponent nigdy nie nazwał mcr, nie miał więc locus, wokół którego dałoby
  się zbudować sąsiedztwo, przez co 2 314 rekordów definiowanych jako kandydaci
  przez przeszukanie z etapu 01 było niewidocznych od etapu 23 wzwyż. Loci
  pochodzą teraz ze zdeduplikowanej tabeli IPG, która niesie ich koordynaty, więc
  analiza sąsiedztw widzi ten sam zbiór kandydatów co klasyfikacja.

  Obok siedziała druga luka: rekordy bez akcesji assembly są zapisywane pod
  NO_ASM, a nie pod katalogiem GCA_/GCF_, i nie ma ich w
  nuc_core_to_assembly.json, więc wyszukiwanie pomijało wszystkie 2 245 z nich.

  Po zamknięciu obu liczba białek flankujących rośnie z 295 505 do 364 205 na
  34 925 z 34 926 kontigów mcr, a 97% kandydatów niesie sąsiedztwo genowe.
  Grupowanie daje 7 641 układów w 1 539 grupach, wobec 5 887 w 1 268.

  Użycie koordynatów usuwa też całkowicie wyszukiwanie po identyfikatorze białka,
  więc wcześniejsza awaria, w której gen mcr bez `protein_id` pochłaniał cały
  replikon, nie może się już w ogóle zdarzyć.

- `docs/threshold_sweep.tsv` przeliczony na poprawionym zbiorze. Zgadza się teraz
  z bazą przy dostarczanych progach, czego poprzednia tabela nie robiła.

## 2026-08-30

### Naprawione

- **Gen mcr bez identyfikatora białka zamieniał cały chromosom w sąsiedztwo**
  (`jobs/flank_proteins_from_gb.py`). CDS bez kwalifikatora `protein_id` czyta się
  jako pusty napis, a 26 genów mcr nie ma identyfikatora, więc pusty napis trafił
  do zbioru szukanych identyfikatorów i każdy nieopisany gen na tych kontigach
  stawał się własnym centrum mcr. Szesnaście chromosomów wniosło 26 907 z 322 300
  białek flankujących, czyli 9,2 procent wejścia do klastrowania, jako zbiory
  genów całego replikonu. Po poprawce klastrowanie daje 6 770 grup ortologów przy
  50 procentach identyczności zamiast 14 097, a grupowanie 5 887 układów w 1 268
  grupach zamiast 6 109 w 1 304.
- Ten sam pusty identyfikator centrował wycinki dla clinkera na niewłaściwym genie
  w `jobs/make_group_clinker.py`. Figury dla dziewięciu grup zawierających dotknięty
  kontig wymagają przegenerowania etapem 24.
- `docs/threshold_sweep.tsv` przeliczony. Tabela w drzewie wyników została
  uruchomiona godzinę przed tym, jak etap 23 przepisał jej wejście, więc opisywała
  poprzednie okno sąsiedztwa.

### Dodane

- **Etap 37**, klastrowanie ortologiczne przy 60, 70, 80 i 90 procentach
  identyczności. Etap 23 klastruje raz, przy 50, co jest jedną odpowiedzią na
  pytanie, które czytelnik powinien móc zmieniać; aplikacja koloruje swoje rysunki
  sąsiedztw genowych według wybranego poziomu.
- `checks/check_stage_outputs.py`. Trzy etapy miały kontrolę kompletności,
  a czterdzieści osiem nie miało żadnej, więc etap, który nic nie zapisał, i tak
  raportował sukces. Skrypt pyta, per etap, czy wyjście istnieje i czy przekracza
  próg, poniżej którego nie schodzi żaden prawdziwy przebieg.
- `docs/usage.md`, `docs/output.md`, `CITATIONS.md`, `README.pl.md` oraz diagram
  pipeline'u w `docs/figures/fig27_pipeline.png`.

### Zmienione

- Każdy skrypt etapu ustawia `set -e`. Trzydzieści osiem tego nie robiło, więc
  polecenie zawodzące w połowie zostawiało resztę skryptu działającą na tym, co
  zdążyło powstać.
- Etapy 01 i 10 zapisują swoje logi do `logs/`, tak jak pozostałe.
- README niesie parametry obok etapów oraz wersje oprogramowania, w których
  powstały opublikowane wyniki.
