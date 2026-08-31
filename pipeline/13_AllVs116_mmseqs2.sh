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
# Alignment mode 3 forces a global alignment: the question is which prototype a
# sequence is, not which region of it matches, and a local alignment would let a
# conserved domain carry a call the whole protein does not support.
# Coverage mode 0 measures coverage over both sequences.
# Coverage and identity are kept permissive here; the family call is made at
# stage 14 from these alignments, not by this filter.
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
echo "                  RESULT CHECK                  "
echo "========================================="

# Proteins in the input FASTA.
grep "^>" "$FASTA_ALL" | sed 's/>//' | awk '{print $1}' | sort > data/results/AllVs116/diag_all_queries.txt
TOTAL_SEQS=$(wc -l < data/results/AllVs116/diag_all_queries.txt)

# Distinct queries returned, to see whether any input went unaligned.
awk '{print $1}' "$OUT_M8" | sort -u > data/results/AllVs116/diag_found_queries.txt
FOUND_SEQS=$(wc -l < data/results/AllVs116/diag_found_queries.txt)

MISSING=$((TOTAL_SEQS - FOUND_SEQS))

echo "input sequences (FASTA): $TOTAL_SEQS"
echo "sequences with an alignment (m8): $FOUND_SEQS"
echo "sequences with no alignment: $MISSING"

if [ "$MISSING" -gt 0 ]; then
    # List the identifiers that returned nothing.
    comm -23 data/results/AllVs116/diag_all_queries.txt data/results/AllVs116/diag_found_queries.txt > data/results/AllVs116/missing_queries_report.txt
    echo "note: the $MISSING unaligned proteins are listed in data/results/AllVs116/missing_queries_report.txt"
else
    echo "every input sequence aligned to at least one reference"
fi
echo "========================================="
