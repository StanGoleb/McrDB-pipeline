#!/bin/bash
# Pobiera metadane BioSample dla wszystkich assembly przez NCBI datasets.
# Wynik: data/results/biosample/biosample.jsonl (po jednym rekordzie assembly na linie).
source config.sh && source "$CONDA_SH"; conda activate mgr
unset NCBI_API_KEY
IN=data_assembly_accessions.txt
OUT=data/results/biosample/biosample.jsonl
: > "$OUT"
mapfile -t ACC < "$IN"
N=${#ACC[@]}; B=200; done_n=0
for ((i=0; i<N; i+=B)); do
  batch=("${ACC[@]:i:B}")
  datasets summary genome accession "${batch[@]}" --as-json-lines >> "$OUT" 2>>logs/biosample_fetch.err || true
  done_n=$((done_n+${#batch[@]}))
  echo "[$(date +%H:%M:%S)] $done_n / $N"
  sleep 1
done
echo "gotowe: $(wc -l < "$OUT") rekordow"
