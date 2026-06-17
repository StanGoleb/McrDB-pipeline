#!/usr/import/env python3
import json
import pandas as pd
from pathlib import Path

jsonl_path = "tmp/assembly_completeness/ncbi_stats.jsonl"
gb_dir = Path("data/nuccore/gb")
coex_dir = Path("data/nuccore/gb_coex")
output_csv = "tmp/assembly_completeness/missing_contigs_report.csv"

results = []

print("[INFO] Parsowanie metadanych NCBI i zliczanie plików na dysku...")
with open(jsonl_path, "r") as f:
    for line in f:
        try:
            data = json.loads(line.strip())
            acc = data.get("accession")
            if not acc: 
                continue
            
            # W NCBI liczba plików to liczba contigów lub scaffoldów
            asm_info = data.get("assembly_info", {})
            asm_stats = asm_info.get("assembly_stats", {})
            
            # Używamy number_of_scaffolds, a jak nie ma, to number_of_contigs
            expected_count = asm_stats.get("number_of_scaffolds") or asm_stats.get("number_of_contigs", 0)
            
            # Zliczanie plików na dysku
            actual_count = 0
            asm_gb = gb_dir / acc
            asm_coex = coex_dir / acc
            
            if asm_gb.exists():
                actual_count += len(list(asm_gb.glob("*.gb")))
            if asm_coex.exists():
                actual_count += len(list(asm_coex.glob("*.gb")))
                
            status = "OK" if int(expected_count) == actual_count else "MISSING_FILES"
            
            # Przypadek brzegowy: co jeśli pobrano więcej plików niż deklaruje NCBI?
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

# Zapisanie wyników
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
    print("\nPrzykładowe genomy z brakami (TOP 10):")
    print(df_missing.head(10).to_string(index=False))

