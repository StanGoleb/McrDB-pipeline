#!/bin/bash

OUT=data/results/amrfinder/nuccore_proteins_amrf.all.tsv
IN_DIR=data/results/amrfinder

# pobierz nagłówek z chunk_1
head -n 1 $IN_DIR/chunk_1_amrf.tsv > $OUT

# dorzuć wszystkie chunk_i bez pierwszej linii
for f in $IN_DIR/chunk_*_amrf.tsv; do
    tail -n +2 "$f" >> "$OUT"
done
