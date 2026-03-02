#!/bin/bash
set -euo pipefail

ROOT="/nfs/users/sgol/mgr"
OUT="$ROOT/data/results/tncomp/blastn/nuccore_merged.blastn"

FULL="$ROOT/data/results/tncomp/blastn/nuccore_contigs.blastn"
SPLIT_DIR="$ROOT/data/results/tncomp"

echo "[INFO] Scalanie tncomp: pełny + 16 splitów"
TMP=$(mktemp)

# --- 1️⃣ pełny plik minus duplikaty z pierwszego splitu ---
FIRST_SPLIT="$SPLIT_DIR/nuccore_split_01/blastn/nuccore_split_01.blastn"
echo "[STEP] Usuwam duplikaty względem $FIRST_SPLIT"
awk 'NR==FNR {k[$1 FS $2 FS $3 FS $4]; next} !($1 FS $2 FS $3 FS $4 in k)' "$FIRST_SPLIT" "$FULL" > "$TMP"

# --- 2️⃣ dopisz wszystkie splity (w tym pierwszy) ---
cat "$FIRST_SPLIT" >> "$TMP"
for f in $(ls -v $SPLIT_DIR/nuccore_split_{02..16}/blastn/*.blastn); do
    echo "[STEP] Dodaję $f"
    cat "$f" >> "$TMP"
done

# --- 3️⃣ wynik ---
mv "$TMP" "$OUT"
echo "[DONE] Wynik zapisano jako: $OUT"
wc -l "$OUT"
