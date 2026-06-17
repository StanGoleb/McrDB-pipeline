#!/usr/bin/env python3
import pandas as pd
from pathlib import Path
from collections import defaultdict

ROOT = Path("/nfs/users/sgol/mgr")

IPG = ROOT / "data/ipg/dedup/ipg_dedup.parquet"
df = pd.read_parquet(IPG)

print("=== DEBUG — contigi mające 3, 4 lub 5 CDS powiązanych z proteinami MCR/MMseq ===")

# Grupowanie: nucleotide -> lista CDS rekordów
groups = defaultdict(list)

for _, row in df.iterrows():
    groups[row["nucleotide"]].append({
        "start": row["start"],
        "stop": row["stop"],
        "strand": row["strand"],
        "protein": row["protein"],
        "query": row["query_accession"],
        "gene": row.get("product_name", None) or row.get("gene", None) or "",
        "product": row.get("product_name", None) or "",
    })

# Tylko contigi z 3–5 rekordami
target_sizes = {3, 4, 5}
hits = {nuc: lst for nuc, lst in groups.items() if len(lst) in target_sizes}

print(f"\n[INFO] Znaleziono {len(hits)} contigów z 3–5 CDS powiązanymi z proteinami.\n")

for nuc, cds_list in sorted(hits.items(), key=lambda x: len(x[1]), reverse=True):
    print("=" * 90)
    print(f"Contig: {nuc}")
    print(f"Liczba CDS powiązanych z proteinami: {len(cds_list)}\n")
    print("CDS list:")

    # sortujemy po pozycji start
    for entry in sorted(cds_list, key=lambda x: x["start"]):
        start = entry["start"]
        stop = entry["stop"]
        strand = entry["strand"]
        prot = entry["protein"]
        query = entry["query"]
        gene = entry["gene"]
        product = entry["product"]

        print(f"  • CDS {start}-{stop} ({strand}), "
              f"protein={prot}, query={query}, "
              f"gene='{gene}', product='{product}'")

    print()

print("\n[OK] Koniec.")
