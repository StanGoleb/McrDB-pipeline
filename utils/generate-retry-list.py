import pandas as pd
from pathlib import Path

df = pd.read_csv("~/mgr/data/results/debug/mmseqs_lost_ids.csv")
dbg = Path("data/debug")
dbg.mkdir(parents=True, exist_ok=True)

(df.loc[df["reason"]=="NO_IPG_HIT", "id"]
   .dropna()
   .drop_duplicates()
   .to_csv(dbg/"no_ipg_hit.txt", index=False, header=False))

(df.loc[df["reason"]=="GB_OR_PARSE_MISS", "id"]
   .dropna()
   .drop_duplicates()
   .to_csv(dbg/"gb_or_parse_miss.txt", index=False, header=False))

print("[OK] Pliki wejściowe przygotowane w data/debug/:")
print(" - no_ipg_hit.txt")
print(" - gb_or_parse_miss.txt")
