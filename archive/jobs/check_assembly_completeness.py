#!/usr/bin/env python3
import os
import time
import argparse
import requests
import pandas as pd
from pathlib import Path
from collections import defaultdict

def scan_local_contigs(directories):
    """
    Skanuje podane katalogi w poszukiwaniu struktur: <assembly_accession>/<contig_accession>.gb
    Zwraca słownik: {assembly_accession: set(contig_accessions)}
    """
    local_data = defaultdict(set)
    for d in directories:
        base_path = Path(d)
        if not base_path.exists():
            print(f"[WARN] Katalog nie istnieje: {base_path}")
            continue
            
        for asm_dir in base_path.iterdir():
            # Pomijamy NO_ASM i pliki, interesują nas tylko katalogi z assembly
            if not asm_dir.is_dir() or asm_dir.name == "NO_ASM":
                continue
                
            asm_acc = asm_dir.name
            for gb_file in asm_dir.glob("*.gb"):
                # Ucinamy rozszerzenie .gb, żeby uzyskać accession contigu (np. NZ_CP012345.1)
                contig_acc = gb_file.stem
                local_data[asm_acc].add(contig_acc)
                
    return local_data

def get_expected_contigs(assembly_acc):
    """
    Odpytuje NCBI Datasets API o raport sekwencji dla danego assembly.
    Zwraca zbiór oczekiwanych accessionów contigów.
    """
    url = f"https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/accession/{assembly_acc}/sequence_reports"
    try:
        # Timeout ustawiony na 10 sekund, by nie zawiesić skryptu
        response = requests.get(url, timeout=10)
        if response.status_code == 200:
            data = response.json()
            contigs = set()
            reports = data.get("reports", [])
            for rep in reports:
                seq_info = rep.get("sequenceInfo", {})
                # NCBI może zwrócić genBankAccession albo refSeqAccession
                acc = seq_info.get("genBankAccession") or seq_info.get("refSeqAccession")
                if acc:
                    contigs.add(acc)
            return contigs
        elif response.status_code == 404:
            print(f"[WARN] Nie znaleziono assembly {assembly_acc} w NCBI Datasets.")
            return None
        else:
            print(f"[WARN] Błąd API dla {assembly_acc}: kod {response.status_code}")
            return None
    except Exception as e:
        print(f"[ERROR] Wyjątek podczas odpytywania o {assembly_acc}: {e}")
        return None

def main(dir_gb, dir_coex, out_report, out_missing):
    print("[INFO] Skanowanie lokalnych katalogów...")
    local_data = scan_local_contigs([dir_gb, dir_coex])
    
    total_assemblies = len(local_data)
    print(f"[INFO] Znaleziono {total_assemblies} unikalnych assembly w danych lokalnych.")
    
    results = []
    all_missing_contigs = []
    
    # Odpytywanie NCBI
    for i, (asm_acc, local_contigs) in enumerate(local_data.items(), 1):
        if i % 50 == 0:
            print(f"[INFO] Przetwarzanie {i}/{total_assemblies}...")
            
        expected_contigs = get_expected_contigs(asm_acc)
        
        # Jeśli API zwróciło błąd, logujemy to i idziemy dalej
        if expected_contigs is None:
            results.append({
                "assembly_accession": asm_acc,
                "local_count": len(local_contigs),
                "expected_count": -1,
                "missing_count": -1,
                "status": "API_ERROR"
            })
            time.sleep(0.4) # Zabezpieczenie przed rate limit
            continue
            
        missing = expected_contigs - local_contigs
        extra = local_contigs - expected_contigs # Contigi lokalne, których nie ma w raporcie NCBI
        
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
                all_missing_contigs.append({
                    "assembly_accession": asm_acc,
                    "missing_contig": m
                })
        
        # Grzeczne odpytywanie API (NCBI zaleca max 3-10 requestów na sekundę)
        time.sleep(0.3)

    # Zapis wyników
    df_results = pd.DataFrame(results)
    df_results.to_csv(out_report, index=False)
    print(f"\n[DONE] Zapisano podsumowanie do: {out_report}")
    
    if all_missing_contigs:
        df_missing = pd.DataFrame(all_missing_contigs)
        df_missing.to_csv(out_missing, index=False)
        print(f"[DONE] Zapisano listę brakujących contigów do: {out_missing}")
        
        total_missing_assemblies = df_results[df_results['missing_count'] > 0].shape[0]
        print(f"\n[PODSUMOWANIE] Assembly z brakami: {total_missing_assemblies} / {total_assemblies}")
        print(f"[PODSUMOWANIE] Łączna liczba brakujących contigów: {len(all_missing_contigs)}")
    else:
        print("\n[SUKCES] Nie brakuje żadnych contigów we wszystkich sprawdzonych assembly!")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Sprawdza kompletność assembly w lokalnych katalogach względem NCBI.")
    parser.add_argument("--gb", type=str, default="data/nuccore/gb", help="Ścieżka do katalogu gb")
    parser.add_argument("--coex", type=str, default="data/nuccore/gb_coex", help="Ścieżka do katalogu gb_coex")
    parser.add_argument("--report", type=str, default="data/results/assembly_completeness_report.csv", help="Plik wyjściowy (podsumowanie)")
    parser.add_argument("--missing", type=str, default="data/results/assembly_missing_contigs.csv", help="Plik wyjściowy (lista braków)")
    
    args = parser.parse_args()
    main(args.gb, args.coex, args.report, args.missing)
