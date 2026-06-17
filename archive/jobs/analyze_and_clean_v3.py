import os
import pandas as pd
from pathlib import Path

gb_dir = Path("data/nuccore/gb")
coex_dir = Path("data/nuccore/gb_coex")
output_del = Path("tmp/assembly_fix/files_to_delete.txt")

# Pobieramy listę problematycznych z raportu
report_path = Path("tmp/assembly_completeness/missing_contigs_report_fixed.csv")
if report_path.exists():
    df_report = pd.read_csv(report_path)
    problematic_ids = df_report[df_report['status'] != 'OK']['assembly_id'].unique().tolist()
else:
    problematic_ids = [d.name for d in coex_dir.iterdir() if d.is_dir()]

to_delete = []
for acc in problematic_ids:
    p_gb = gb_dir / acc
    p_coex = coex_dir / acc
    
    files_gb = set([f.stem for f in p_gb.glob("*.gb")]) if p_gb.exists() else set()
    files_coex = set([f.stem for f in p_coex.glob("*.gb")]) if p_coex.exists() else set()
    
    for f in files_coex:
        pure_acc = f.replace("NZ_", "")
        # Jeśli plik jest już w głównym folderze (z NZ_ lub bez) - do usunięcia z coex
        if pure_acc in files_gb or f"NZ_{pure_acc}" in files_gb:
            to_delete.append(p_coex / f"{f}.gb")
        # Jeśli w samym coex mamy duble NZ_ vs bez NZ_
        elif not f.startswith("NZ_") and f"NZ_{f}" in files_coex:
            to_delete.append(p_coex / f"{f}.gb")

with open(output_del, "w") as f:
    for item in to_delete:
        f.write(f"{item}\n")
