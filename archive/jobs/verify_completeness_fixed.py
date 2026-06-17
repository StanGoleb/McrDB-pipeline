#!/usr/bin/env python3
import json
import pandas as pd
from pathlib import Path

# Funkcja rekurencyjnie szukająca klucza - całkowicie odporna na zmiany schematu JSON w NCBI!
def get_stat(data, key):
    if isinstance(data, dict):
        if key in data:
            return data[key]
        for v in data.values():
            res = get_stat(v, key)
            if res is not None:
                return res
    elif isinstance(data, list):
        for item in data:
            res = get_stat(item, key)
            if res is not None:
                return res
    return None

jsonl_path = "tmp/assembly_completeness/ncbi_stats.jsonl"
gb_dir = Path("data/nuccore/gb")
coex_dir = Path("data/nuccore/gb_coex")
output_csv = "tmp/assembly_completeness/missing_contigs_report_fixed.csv"

results = []

print("[INFO] Ponowne parsowanie metadanych NCBI (nowa, bezpieczna logika) i zliczanie plików...")

with open(jsonl_path, "r") as f:
    for line in f:
        try:
            data = json.loads(line.strip())
            acc = get_stat(data, "accession")
            if not acc: 
                continue
            
            # Szukamy kluczy po całym JSON-ie
            expected_count = get_stat(data, "number_of_scaffolds")
            if expected_count is None:
                expected_count = get_stat(data, "number_of_contigs")
                
            if expected_count is None:
                expected_count = 0
                
            actual_count = 0
            asm_gb = gb_dir / acc
            asm_coex = coex_dir / acc
            
            if asm_gb.exists():
                actual_count += len(list(asm_gb.glob("*.gb")))
            if asm_coex.exists():
                actual_count += len(list(asm_coex.glob("*.gb")))
                
            status = "OK" if int(expected_count) == actual_count else "MISSING_FILES"
            
            if actual_count > int(expected_count):
                status = "TOO_MANY_FILES"
                
            diff = int(expected_count) - actual_count
            
            results.append({
                "assembly_id": acc,
                "expected_contigs": int(expected_count),
                "actual_downloaded": actual_count,
                "missing_count": diff,
                "status": status
            })
        except Exception as e:
            print(f"[ERROR] Błąd podczas parsowania JSONL dla linii: {e}")

df = pd.DataFrame(results)
df.to_csv(output_csv, index=False)

df_missing = df[df["status"] != "OK"]

print("\n=========================================")
print("            RAPORT KOMPLETNOŚCI")
print("=========================================")
print(f"Sprawdzono genomów: {len(df)}")
print(f"Genomy KOMPLETNE:   {len(df[df['status'] == 'OK'])}")
print(f"Genomy Z BRAKAMI:   {len(df[df['status'] == 'MISSING_FILES'])}")
print(f"Genomy Z NADMIAREM: {len(df[df['status'] == 'TOO_MANY_FILES'])}")
print("=========================================")
print(f"[DONE] Szczegółowy raport zapisano w: {output_csv}")

if not df_missing.empty:
    print("\nPrzykładowe genomy z problemami (TOP 10):")
    # Sortujemy najpierw po statusie, a potem po wielkości błędu, żeby pokazać braki na górze
    print(df_missing.sort_values(by=["status", "missing_count"], ascending=[True, False]).head(10).to_string(index=False))

