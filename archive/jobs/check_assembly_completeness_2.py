#!/usr/bin/env python3
import os
import time
import argparse
import requests
import pandas as pd
from pathlib import Path
from collections import defaultdict

def scan_local_contigs(directories):
    local_data = defaultdict(set)
    for d in directories:
        base_path = Path(d)
        if not base_path.exists():
            continue
        for asm_dir in base_path.iterdir():
            if not asm_dir.is_dir() or asm_dir.name == "NO_ASM":
                continue
            asm_acc = asm_dir.name
            for gb_file in asm_dir.glob("*.gb"):
                local_data[asm_acc].add(gb_file.stem)
    return local_data

def get_expected_contigs(assembly_acc, max_retries=4):
    url = f"https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/accession/{assembly_acc}/sequence_reports"
    
    for attempt in range(max_retries):
        try:
            response = requests.get(url, timeout=15)
            if response.status_code == 200:
                data = response.json()
                contigs = set()
                for rep in data.get("reports", []):
                    seq_info = rep.get("sequenceInfo", {})
                    acc = seq_info.get("genBankAccession") or seq_info.get("refSeqAccession")
                    if acc:
                        contigs.add(acc)
                return contigs
            elif response.status_code == 404:
                # 404 oznacza, że NCBI naprawdę nie ma tego assembly, nie ma sensu ponawiać
                return None
            else:
                print(f"[WARN] Błąd API dla {assembly_acc}: {response.status_code}. Próba {attempt+1}/{max_retries}...")
                time.sleep(2 ** attempt) # Czekaj 1s, 2s, 4s...
        except Exception as e:
            print(f"[WARN] Wyjątek dla {assembly_acc} (próba {attempt+1}/{max_retries}): {type(e).__name__}")
            time.sleep(2 ** attempt)
            
    print(f"[ERROR] Nie udało się pobrać danych dla {assembly_acc} po {max_retries} próbach.")
    return None

def main(dir_gb, dir_coex, out_report, out_missing):
    print("[INFO] Skanowanie lokalnych katalogów...")
    local_data = scan_local_contigs([dir_gb, dir_coex])
    
    # Próba wczytania poprzednich wyników, żeby pominąć to, co już się udało
    existing_results = {}
    if Path(out_report).exists():
        print(f"[INFO] Znaleziono poprzedni raport: {out_report}. Ładowanie...")
        try:
            df_old = pd.read_csv(out_report)
            for _, row in df_old.iterrows():
                # Zachowujemy w pamięci tylko te, które się powiodły lub faktycznie mają braki
                if row['status'] != 'API_ERROR':
                    existing_results[row['assembly_accession']] = row.to_dict()
        except Exception as e:
            print(f"[WARN] Nie udało się wczytać poprzedniego raportu: {e}")

    total_assemblies = len(local_data)
    print(f"[INFO] Znaleziono {total_assemblies} unikalnych assembly w danych lokalnych.")
    print(f"[INFO] Z czego {len(existing_results)} jest już sprawdzonych (status OK lub MISSING).")
    
    results = []
    all_missing_contigs = []
    
    assemblies_to_check = [acc for acc in local_data.keys() if acc not in existing_results]
    print(f"[INFO] Do odpytania pozostało: {len(assemblies_to_check)} assembly.")

    for i, asm_acc in enumerate(assemblies_to_check, 1):
        if i % 10 == 0:
            print(f"[INFO] Przetwarzanie brakujących: {i}/{len(assemblies_to_check)}...")
            
        local_contigs = local_data[asm_acc]
        expected_contigs = get_expected_contigs(asm_acc)
        
        if expected_contigs is None:
            results.append({
                "assembly_accession": asm_acc,
                "local_count": len(local_contigs),
                "expected_count": -1,
                "missing_count": -1,
                "extra_local_count": -1,
                "status": "API_ERROR"
            })
            continue
            
        missing = expected_contigs - local_contigs
        extra = local_contigs - expected_contigs
        
        results.append({
            "assembly_accession": asm_acc,
            "local_count": len(local_contigs),
            "expected_count": len(expected_contigs),
            "missing_count": len(missing),
            "extra_local_count": len(extra),
            "status": "OK" if len(missing) == 0 else "MISSING_CONTIGS"
        })
        
        if missing:
            for m in missing:
                all_missing_contigs.append({"assembly_accession": asm_acc, "missing_contig": m})
        
        time.sleep(0.3)

    # Łączymy stare, udane wyniki z nowymi
    final_results = list(existing_results.values()) + results
    df_results = pd.DataFrame(final_results)
    df_results.to_csv(out_report, index=False)
    
    # Obsługa brakujących contigów
    if all_missing_contigs:
        # Dopisywanie do istniejącego pliku braków lub tworzenie nowego
        df_new_missing = pd.DataFrame(all_missing_contigs)
        if Path(out_missing).exists():
            df_old_missing = pd.read_csv(out_missing)
            df_final_missing = pd.concat([df_old_missing, df_new_missing]).drop_duplicates()
        else:
            df_final_missing = df_new_missing
        df_final_missing.to_csv(out_missing, index=False)

    # Lepsze i uczciwe podsumowanie:
    count_ok = df_results[df_results['status'] == 'OK'].shape[0]
    count_missing = df_results[df_results['status'] == 'MISSING_CONTIGS'].shape[0]
    count_error = df_results[df_results['status'] == 'API_ERROR'].shape[0]

    print("\n=========================================")
    print("           RAPORT KOŃCOWY")
    print("=========================================")
    print(f"Suma wszystkich assembly: {len(df_results)}")
    print(f"✅ Status OK (kompletne): {count_ok}")
    print(f"⚠️ Status MISSING_CONTIGS: {count_missing}")
    print(f"❌ Status API_ERROR (nadal błędy): {count_error}")
    print("=========================================")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--gb", type=str, default="data/nuccore/gb")
    parser.add_argument("--coex", type=str, default="data/nuccore/gb_coex")
    parser.add_argument("--report", type=str, default="tmp/assembly_completeness/assembly_completeness_report.csv")
    parser.add_argument("--missing", type=str, default="tmp/assembly_completeness/assembly_missing_contigs.csv")
    args = parser.parse_args()
    main(args.gb, args.coex, args.report, args.missing)
