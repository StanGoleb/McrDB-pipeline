# Pipeline McrDB

Buduje bazy stojące za **MCRDB**, katalogiem genów mobilnej oporności na
kolistynę (*mcr*) i ich kontekstu genomowego. Zbiór kandydatów wyznacza
przeszukanie białek referencyjnych mcr względem bazy NCBI nr programem MMseqs2,
więc trafiają do niego także homologi, których deponujący nigdy nie nazwał mcr.
Każdy kandydat jest prowadzony przez swoją grupę białek identycznych (IPG) do
genomów, które go niosą; te rekordy są pobierane i adnotowane, przypisanie
rodziny następuje względem białek referencyjnych, a wynik trafia do SQLite.

Aplikacja webowa jest w osobnym repozytorium (McrDB-app).

*Wersja angielska: [README.md](README.md).*

## Pipeline

![Pipeline jako graf skierowany](docs/figures/fig27_pipeline.png)

Etapy to numerowane skrypty SLURM. Każdy czyta `config.sh` ze ścieżkami
i poświadczeniami, aktywuje środowisko conda i wywołuje Pythona z `jobs/`. Numer
wyznacza kolejność; etapy w obrębie fazy są niezależne, o ile nie łączy ich
wejście, a etap zatrzymuje się natychmiast, gdy brakuje potrzebnego mu pliku.
Figurę odtwarza `python3 utils/make_pipeline_figure.py docs/figures`.

Ścieżki w tabelach są względem katalogu z danymi.

W kolumnie komend stoi to, co faktycznie liczy: narzędzie i istotne ustawienia. Gdzie etap uruchamia wyłącznie kod z tego repozytorium, komendą jest skrypt; gdzie steruje narzędziem, skrypt jest w nawiasie.

### 1. Zbieranie rekordów

| etap | komenda | in | out |
|------|---------|----|-----|
| `01_search_nr` | `mmseqs search … -s 7.5 --min-seq-id 0.5 -c 0.6` | białka referencyjne mcr, nr | `mmseqs/raw/mcr_vs_nr.m8` |
| `02_fetch_proteins` | `efetch db=protein rettype=fasta` (`jobs/fetch_proteins.py`) | `mmseqs/raw/mcr_vs_nr.m8` | `mmseqs/processed/mmseqs_targets.faa` |
| `03_fetch_ipg` | `efetch db=ipg retmode=xml` (`jobs/fetch_ipg.py`) | `mmseqs/processed/mmseqs_targets.faa` | `ipg/raw/ipg_full.parquet` |
| `04_dedup` | `jobs/dedup.py` | `ipg/raw/ipg_full.parquet` | `ipg/dedup/ipg_dedup.parquet` |
| `05_fetch_nuccore` | `datasets summary genome accession --report sequence`, then `efetch db=nuccore rettype=gbwithparts` (`jobs/fetch_nuccore.py`) | `ipg/dedup/ipg_dedup.parquet` | `nuccore/gb/`, `nuccore/gb_coex/` |
| `06_parse_nuccore` | `Bio.SeqIO.parse(…, "genbank")` (`jobs/parse_nuccore.py`) | `nuccore/gb/`, `nuccore/gb_coex/` | `assemblies/parsed/`: metadane kontigów, tabela CDS, translacje CDS, sekwencje kontigów |
| `07_extract_mcr_flanks` | `jobs/extract_mcr_flanks.py` | `assemblies/parsed/cds_features.parquet` | `assemblies/parsed/cds_features_annotated.parquet`, `results/flanks/` |
| `08_annotate_nuccore_meta` | `jobs/annotate_nuccore_meta.py` | `assemblies/parsed/nuccore_meta.parquet` | `nuccore/meta/nuccore_meta_annotated.parquet` |
| `09_fetch_biosample` | `datasets summary genome accession --as-json-lines` (`jobs/fetch_biosample.sh`) | akcesje assembly | `results/biosample/` |

Etap 05 pobiera dwa zbiory: kontigi niosące kandydata oraz pozostałe kontigi
tych samych assembly. Drugi zbiór pozwala zapytać, czy gen znaleziony obok mcr
występuje też gdzie indziej w tym samym genomie. Oba parsuje etap 06, który
uznaje kontig za mcr wtedy, gdy zdeduplikowany zbiór umieszcza na nim gen mcr.

### 2. Adnotacja kontekstu genomowego

| etap | komenda | in | out |
|------|---------|----|-----|
| `10_annotate_contigs_genomad` | `genomad end-to-end` | `assemblies/parsed/nuccore_contigs.fna` | `results/genomad/` |
| `11_annotate_contigs_mobsuite` | `mob_recon` | `assemblies/parsed/nuccore_contigs.fna` | `results/mobsuite/` |
| `12_annotate_contigs_tncomp` | `TnComp_finder.py -i 90 -c 95` | `assemblies/parsed/nuccore_contigs.fna` | `results/tncomp/` |
| `13_split_proteins` | `jobs/split_proteins.py` | `assemblies/parsed/nuccore_proteins.faa` | `assemblies/split_10k/` |
| `14_annotate_proteins_amrfinder` | `amrfinder -p` | `assemblies/split_10k/` | `results/amrfinder/` |
| `15_annotate_proteins_metgenedb` | `mmseqs easy-search … --min-seq-id 0.4 -c 0.7 -e 1e-5` | `assemblies/parsed/nuccore_proteins.faa` | `results/metgenedb/proteins_vs_metgenedb.m8` |
| `16_annotate_proteins_methmm` | `hmmsearch -E 1e-5` | `assemblies/split_10k/` | `results/methmm/` |
| `17_annotate_proteins_eggnog` | `emapper.py -m diamond` | `assemblies/parsed/nuccore_proteins.faa` | `results/eggnog/nuccore_proteins.emapper.annotations` |
| `18_parse_eggnog` | `jobs/parse_eggnog.py` | `results/eggnog/nuccore_proteins.emapper.annotations` | `results/eggnog/eggnog_function.tsv` |
| `19_annotate_islands_dimob` | `islandpath` (`jobs/annotate_islands_dimob.py`) | `assemblies/parsed/cds_features_annotated.parquet` | `results/islands/` |

geNomad, MOB-suite i TnComp_finder czytają kontigi niosące mcr. Adnotacje
białkowe obejmują każdy CDS każdego pobranego rekordu — zarówno kontigi z mcr,
jak i pozostałe kontigi ich assembly.

Wyspy liczone są na kontigach mcr, które geNomad przypisał do chromosomu.
IslandPath-DIMOB to jedna z czterech metod składających się na IslandViewer
i jedyna stosowalna tutaj: pozostałe trzy wymagają zamkniętego genomu albo
blisko spokrewnionych genomów do porównania.

### 3. Klasyfikacja rekordów

| etap | komenda | in | out |
|------|---------|----|-----|
| `20_extract_dedup_seqs` | `jobs/extract_dedup_seqs.py` | `ipg/dedup/ipg_dedup.parquet`, `assemblies/parsed/nuccore_proteins.faa` | `results/AllVs116/filtered_proteins.fasta` |
| `21_search_reference` | `mmseqs search -s 9.5 --alignment-mode 3 -c 0.5` | `results/AllVs116/filtered_proteins.fasta`, białka referencyjne mcr | `results/AllVs116/mmseqsAllVs116_2.m8` |
| `22_add_closest_ref` | `jobs/add_closest_ref_mmseqs.py` | `results/AllVs116/mmseqsAllVs116_2.m8`, `ipg/dedup/ipg_dedup.parquet` | `ipg/meta/ipg_dedup_closest_ref.csv` |

Uliniowienie jest globalne: pytamy, którym białkiem referencyjnym jest dana
sekwencja, a nie który jej fragment pasuje — uliniowienie lokalne pozwoliłoby
zachowanej domenie przesądzić o przypisaniu, którego całe białko nie potwierdza.

### 4. Budowa baz

| etap | komenda | in | out |
|------|---------|----|-----|
| `23_build_protein_table` | `jobs/build_protein_database.py` | `ipg/meta/ipg_dedup_closest_ref.csv` | `results/extracted_metadata/proteins_v2.parquet` |
| `24_build_proteins_sqlite` | `jobs/build_sqlite_db.py` | `results/extracted_metadata/proteins_v2.parquet`, `results/AllVs116/mmseqsAllVs116_2.m8` | `proteins_v2.sqlite`, `mmseqs_index.sqlite` |
| `25_normalise_proteins` | `jobs/refactor_transform.py` | `results/extracted_metadata/proteins_v2.sqlite` | `results/extracted_metadata/proteins_refactored.sqlite` |
| `26_build_genome_database` | `jobs/build_genome_database.py` | znormalizowane białka, metadane kontigów, wszystkie wyjścia adnotacji | `results/genomes/genomes_v5.sqlite` |
| `27_build_contig_cds` | `jobs/contig_cds.py` | `assemblies/parsed/cds_features_annotated.parquet` | `results/neighborhoods/contig_cds.tsv` |

Etap 25 normalizuje gospodarza i datę zbioru, nadaje stabilne `mcrdb_id`
i przedrostkuje kolumny wedle pochodzenia wartości: `src_` dla tego, co mówi
depozyt, `mcrdb_` dla tego, co wyprowadza ta praca. Etap 27 zapisuje CDS, które
rysuje aplikacja — okno szersze niż to, które mierzy analiza sąsiedztw.

### 5. Sąsiedztwa genowe

| etap | komenda | in | out |
|------|---------|----|-----|
| `28_cluster_flank_proteins` | `mmseqs easy-cluster -c 0.8 --cov-mode 0` przy identyczności 0.5, 0.6, 0.7, 0.8 i 0.9 (`jobs/flank_proteins_from_gb.py`) | `ipg/dedup/ipg_dedup.parquet`, `nuccore/gb/` | `results/neighborhoods/flankseq/` |
| `29_group_neighborhoods` | `jobs/group_neighborhoods.py` | `results/neighborhoods/flankseq/` | `neighborhood_group_map.tsv`, `neighborhood_variant_map.tsv`, `neighborhood_group_reps.tsv` |
| `30_clinker_groups` | `clinker` (`jobs/make_group_clinker.py`) | `neighborhood_variant_map.tsv`, tabela CDS | `results/clinker_groups/` |
| `31_threshold_sweep` | `mmseqs easy-cluster` przy identyczności 0.3–0.9 × Jaccard 0.3, 0.5, 0.7 | `results/neighborhoods/flankseq/flank_proteins.faa` | `results/neighborhoods/sweep/sweep.tsv` |
| `32_bigscape` | `bigscape cluster --mix --no-classify` | `results/clinker_groups/` | `results/bigscape/out/` |

`FLANK_BP` w `config.sh` określa, jak daleko po obu stronach genu mcr sięga jego
sąsiedztwo. Etap 28 klastruje białka flankujące w rodziny genów na pięciu
poziomach identyczności, z czego 0.5 jest tym, którego używa grupowanie; etap 29
sprowadza każde locus do zbioru rodzin wokół niego, zwija identyczne zbiory
w układy i grupuje układy dzielące co najmniej `NEIGHBOURHOOD_JACCARD` swojej
zawartości. Etap 30 przyjmuje `CLINKER_MODE=top` dla czytelnej figury na grupę,
`full` dla wszystkich wariantów największych grup i `CLINKER_REDRAW=1` do
przerysowania z wyciętych już wcinek.

### 6. Analizy dodatkowe

| etap | komenda | in | out |
|------|---------|----|-----|
| `33_vcontact` | `vcontact2 --rel-mode Diamond --pcs-mode MCL --vcs-mode ClusterONE` (`jobs/vcontact_prep.py --target`) | `results/genomad/`, `ipg/dedup/ipg_dedup.parquet` | `results/vcontact_virus/out/`, `results/vcontact_plasmid/out/` |
| `34_compress_gb_archive` | `gzip` | `nuccore/` | to samo drzewo skompresowane |

`VCONTACT_TARGET=virus` zestawia kontigi przypisane przez geNomada do wirusów
z referencyjnym zbiorem fagów. `VCONTACT_TARGET=plasmid` zadaje to samo pytanie
plazmidom mcr o długości co najmniej `PLASMID_MIN_BP`: geNomad nie ma klasy
fago-plazmidu i przypisuje taki replikon do plazmidów, więc plazmid dzielący
zawartość białkową z opisanymi fagami jest kandydatem na fago-plazmid. Ten
przebieg jest wcześniej derreplikowany, bo duże replikony mcr są niemal
identyczne między izolatami.

## Deduplikacja

Duplikat to ta sama obserwacja biologiczna zapisana dwa razy. Ten sam gen
w innym izolacie to klon i zostaje. Etap 04 stosuje trzy reguły, w tej
kolejności, i raportuje, ile każda usunęła:

1. **To samo locus na bliźniaczych rekordach jednej sekwencji.** NCBI nadaje
   genomowi akcesję INSDC i RefSeq, więc locus występuje dwa razy przy
   identycznych współrzędnych. Wiersze są grupowane po rdzeniu nukleotydowym —
   akcesji bez przedrostka RefSeq i wersji — wraz ze start, stop i nicią;
   zostaje wiersz RefSeq.
2. **To samo locus powtórzone na kontigach jednego assembly.** Locus rozłożone
   na kilka kontigów WGS jednego assembly to jedna obserwacja. Wiersze są
   grupowane po assembly, start, stop i nici.
3. **RefSeqGene.** Rekord `NG_` to kuratorowana kopia referencyjna genu, nie
   izolat, i znika, gdy to samo białko jest też na rekordzie genomowym.

Czego żadna z nich nie łapie: kompletnego replikonu, którego kopia RefSeq
została przemianowana zamiast opatrzona przedrostkiem (`CP…` wobec `NC…`).
Rdzenie akcesji są inne, współrzędne inne, a w rekordzie nie ma nic, co by je
łączyło.

Każda akcesja zwinięta w ocalały wiersz zostaje przy nim jako odsyłacz, więc nic
nie ginie — jest tylko scalone.

## Uruchamianie

```bash
conda env create -f environment.yml
cp .env.example .env          # ścieżki, poświadczenia NCBI, bazy referencyjne
sbatch pipeline/01_search_nr.sh
```

`environment.yml` to jedno środowisko, którego używa każdy etap; `.env` jest
w `.gitignore` i zawiera prawdziwy klucz API, więc nigdy go nie commituj. Postęp
trafia do `logs/<nazwa>_<jobid>.out`, błędy do odpowiadającego `.err`.

## Cytowanie

`CITATIONS.md` wymienia każde narzędzie z wersją i publikacją źródłową. Cytuj
narzędzia obok tej pracy.

## Licencja

Kod: MIT, patrz `LICENSE`. Dane, które powstają, nie są nią objęte — pochodzą
z NCBI (nr, RefSeq, GenBank, Identical Protein Groups, BioSample) i z baz
referencyjnych wymienionych wyżej, każda z własnymi warunkami.
