import os
import pandas as pd
from pathlib import Path

gb_dir = Path("data/nuccore/gb")
coex_dir = Path("data/nuccore/gb_coex")
output_del = Path("tmp/assembly_fix/files_to_delete.txt")

df_report = pd.read_csv("tmp/assembly_completeness/missing_contigs_report_fixed.csv")
problematic_ids = df_report[df_report['status'] != 'OK']['assembly_id'].tolist()

to_delete = []

for acc in problematic_ids:
    p_gb = gb_dir / acc
    p_coex = coex_dir / acc
    
    files_gb = set([f.stem for f in p_gb.glob("*.gb")]) if p_gb.exists() else set()
    files_coex = set([f.stem for f in p_coex.glob("*.gb")]) if p_coex.exists() else set()

    for f in files_coex:
        pure_acc = f.replace("NZ_", "")
        # Jeśli plik jest już w GB (w jakiejkolwiek formie), usuwamy z COEX
        if pure_acc in files_gb or f"NZ_{pure_acc}" in files_gb:
            to_delete.append(p_coex / f"{f}.gb")
            continue
        
        # Jeśli mamy duplikat RefSeq/GenBank w samym COEX, zostawiamy NZ_
        if not f.startswith("NZ_") and f"NZ_{f}" in files_coex:
            to_delete.append(p_coex / f"{f}.gb")

with open(output_del, "w") as f:
    for item in to_delete:
        f.write(f"{item}\n")
