#!/bin/bash
#SBATCH -J mmseqs_all_vs_116
#SBATCH -n 20
#SBATCH --mem=120G
#SBATCH -o logs/mmseqs_allvs116_%j.out
#SBATCH -e logs/mmseqs_allvs116_%j.err
#SBATCH -w hpc2

source config.sh && source "$CONDA_SH"
conda activate mgr

set -euo pipefail

MMSEQS=${MMSEQS:-mmseqs}
TMPDIR=data/mmseqs/tmp_allvs116_2
mkdir -p "$TMPDIR"

FASTA_ALL=data/results/AllVs116/filtered_proteins.fasta
FASTA_116=data/results/AllVs116/ref116_proteins.fasta
DB_QUERY=${TMPDIR}/queryDB
DB_TARGET=${TMPDIR}/targetDB
RESULT=${TMPDIR}/resultDB
OUT_M8=data/results/AllVs116/mmseqsAllVs116_2.m8

echo "1. Tworzenie baz MMseqs..."
$MMSEQS createdb "$FASTA_ALL" "$DB_QUERY"
$MMSEQS createdb "$FASTA_116" "$DB_TARGET"

echo "2. Uruchamianie wyszukiwania (Alignment Globalny)..."
# Zmiany: 
# --alignment-mode 3 -> wymusza dopasowanie globalne
# --cov-mode 0 -> pokrycie liczone dla obu sekwencji
# Złagodziłem -c do 0.5 i --min-seq-id do 0.3, żeby sprawdzić, czy braki wynikają z rygorystycznych filtrów
$MMSEQS search "$DB_QUERY" "$DB_TARGET" "$RESULT" "$TMPDIR" \
    -s 9.5 \
    --alignment-mode 3 \
    --min-seq-id 0.3 \
    -c 0.5 \
    -k 0 \
    -e 0.001

echo "3. Konwersja do formatu tabelarycznego..."
$MMSEQS convertalis "$DB_QUERY" "$DB_TARGET" "$RESULT" "$OUT_M8" \
    --format-output 'query,target,pident,alnlen,qstart,qend,tstart,tend,evalue,bits,qlen,tlen'

echo "MMSEQS all-vs-116 finished -> $OUT_M8"

echo ""
echo "========================================="
echo "           DIAGNOSTYKA WYNIKÓW           "
echo "========================================="

# Policz ile mamy białek w wejściowym FASTA (usuwamy znak '>' i bierzemy tylko ID)
grep "^>" "$FASTA_ALL" | sed 's/>//' | awk '{print $1}' | sort > data/results/AllVs116/diag_all_queries.txt
TOTAL_SEQS=$(wc -l < data/results/AllVs116/diag_all_queries.txt)

# Policz ile unikalnych zapytań (kolumna 1) zwrócił MMseqs w pliku m8
awk '{print $1}' "$OUT_M8" | sort -u > data/results/AllVs116/diag_found_queries.txt
FOUND_SEQS=$(wc -l < data/results/AllVs116/diag_found_queries.txt)

MISSING=$((TOTAL_SEQS - FOUND_SEQS))

echo "Liczba sekwencji wejściowych (FASTA): $TOTAL_SEQS"
echo "Liczba sekwencji z dopasowaniem (M8): $FOUND_SEQS"
echo "Brakujące sekwencje: $MISSING"

if [ "$MISSING" -gt 0 ]; then
    # Wyłuskaj te ID, których nie ma w wynikach
    comm -23 data/results/AllVs116/diag_all_queries.txt data/results/AllVs116/diag_found_queries.txt > data/results/AllVs116/missing_queries_report.txt
    echo "UWAGA: Lista $MISSING brakujących białek została zapisana do: data/results/AllVs116/missing_queries_report.txt"
else
    echo "SUKCES: Wszystkie sekwencje z FASTA znalazły swoje dopasowanie w referencjach!"
fi
echo "========================================="
