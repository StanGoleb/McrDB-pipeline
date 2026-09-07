#!/bin/bash
#SBATCH -J search_reference
#SBATCH -n 20
#SBATCH --mem=120G
#SBATCH -w hpc2
#SBATCH -o logs/search_reference_%j.out
#SBATCH -e logs/search_reference_%j.err
#
# Align every record against the mcr reference proteins.
#
# Alignment mode 3 forces a global alignment: the question is which reference a
# sequence is, not which region of it matches, and a local alignment would let a
# conserved domain carry a call the whole protein does not support. Coverage and
# identity stay permissive here; the call is made from these alignments at the
# next stage, not by this filter.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

AV="$RESULTS/AllVs116"
FASTA_ALL="$AV/filtered_proteins.fasta"
OUT_M8="$AV/mmseqsAllVs116_2.m8"
require "$FASTA_ALL" "$MCR_REFERENCE"
TMPDIR="$DATA/mmseqs/tmp_allvs116"
mkdir -p "$TMPDIR"

mmseqs createdb "$FASTA_ALL" "$TMPDIR/queryDB"
mmseqs createdb "$MCR_REFERENCE" "$TMPDIR/targetDB"
mmseqs search "$TMPDIR/queryDB" "$TMPDIR/targetDB" "$TMPDIR/resultDB" "$TMPDIR" \
    -s 9.5 --alignment-mode 3 --min-seq-id 0.3 -c 0.5 -k 0 -e 0.001
mmseqs convertalis "$TMPDIR/queryDB" "$TMPDIR/targetDB" "$TMPDIR/resultDB" "$OUT_M8" \
    --format-output 'query,target,pident,alnlen,qstart,qend,tstart,tend,evalue,bits,qlen,tlen'

# Every input sequence must reach the alignment table; the ones that do not are
# listed so the gap is visible rather than silently carried forward.
grep "^>" "$FASTA_ALL" | sed 's/>//' | awk '{print $1}' | sort -u > "$AV/diag_all_queries.txt"
awk '{print $1}' "$OUT_M8" | sort -u > "$AV/diag_found_queries.txt"
comm -23 "$AV/diag_all_queries.txt" "$AV/diag_found_queries.txt" > "$AV/missing_queries_report.txt"
echo "input: $(wc -l < "$AV/diag_all_queries.txt")  aligned: $(wc -l < "$AV/diag_found_queries.txt")  unaligned: $(wc -l < "$AV/missing_queries_report.txt")"
