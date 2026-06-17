import json
import os
import pandas as pd
from pathlib import Path
import subprocess

def get_files_in_asm(acc, gb_dir, coex_dir):
    files = []
    for d in [gb_dir / acc, coex_dir / acc]:
        if d.exists():
            files.extend([f.name.replace('.gb', '') for f in d.glob("*.gb")])
    return set(files)

gb_dir = Path("data/nuccore/gb")
coex_dir = Path("data/nuccore/gb_coex")
report_fixed = "tmp/assembly_completeness/missing_contigs_report_fixed.csv"
output_download = "tmp/assembly_fix/accessions_to_fetch.txt"
output_excess = "tmp/assembly_fix/excess_files_detailed.txt"

df = pd.read_csv(report_fixed)

print("[INFO] Rozpoczynam szczegółową analizę brakujących i nadmiarowych plików...")

with open(output_download, "w") as f_down, open(output_excess, "w") as f_ex:
    for _, row in df.iterrows():
        acc = row['assembly_id']
        status = row['status']
        
        if status == "OK":
            continue
            
        # Pobieramy listę wszystkich accessions dla tego assembly z NCBI Datasets
        # To jest jedyny pewny sposób, żeby wiedzieć co POWINNO być
        try:
            cmd = f"datasets summary genome accession {acc} --report sequence --as-json-lines"
            result = subprocess.check_output(cmd, shell=True).decode()
            
            expected_accessions = set()
            for line in result.splitlines():
                if not line.strip(): continue
                data = json.loads(line)
                # Wyciągamy accession contigu/scaffoldu
                seq_acc = data.get('accession')
                if seq_acc:
                    expected_accessions.add(seq_acc)
            
            actual_accessions = get_files_in_asm(acc, gb_dir, coex_dir)
            
            if status == "MISSING_FILES":
                missing = expected_accessions - actual_accessions
                for m in missing:
                    f_down.write(f"{m}\t{acc}\n")
            
            if status == "TOO_MANY_FILES":
                excess = actual_accessions - expected_accessions
                f_ex.write(f"ASSEMBLY: {acc}\n")
                f_ex.write(f"Expected count: {len(expected_accessions)}, Actual: {len(actual_accessions)}\n")
                f_ex.write(f"EXCESS FILES: {', '.join(excess)}\n")
                f_ex.write("-" * 30 + "\n")
                
        except Exception as e:
            print(f"[ERROR] Problem z {acc}: {e}")

print(f"[DONE] Lista do pobrania: {output_download}")
print(f"[DONE] Szczegóły nadmiarowych: {output_excess}")
