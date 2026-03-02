#!/usr/bin/env python3
import re
from pathlib import Path
import pandas as pd

ROOT = Path("/nfs/users/sgol/mgr")

# --- 1) Wczytaj listę ID z MMseqs ---
mmseqs_ids = []
with open(ROOT / "data/mmseqs/processed/mmseqs_targets.faa") as f:
    for line in f:
        if line.startswith(">"):
            mmseqs_ids.append(line.strip()[1:].split()[0])
mmseqs_ids = pd.Series(mmseqs_ids, name="id").drop_duplicates()

def strip_ver(x: str) -> str:
    m = re.match(r"^(.+?)\.\d+$", x)
    return m.group(1) if m else x

def id_kind(x: str) -> str:
    # prosta klasyfikacja prefiksu
    if x.startswith(("WP_", "YP_", "NP_", "XP_", "ZP_")):
        return x.split("_", 1)[0]
    if re.match(r"^[A-Z]{2,}\d", x):  # np. MDR2187079.1
        return re.match(r"^([A-Z]+)", x).group(1)
    return "OTHER"

df_ids = pd.DataFrame({"id": mmseqs_ids})
df_ids["id_nover"] = df_ids["id"].map(strip_ver)
df_ids["kind"] = df_ids["id"].map(id_kind)

# --- 2) Wczytaj IPG (raw), sprawdź obecność i nucleotide ---
ipg = pd.read_parquet(ROOT / "data/ipg/raw/ipg_full.parquet")
ipg["has_nuc"] = ipg["nucleotide"].notna() & (ipg["nucleotide"].astype(str) != "")

# obecność w IPG po query_accession
in_ipg = ipg.groupby("query_accession").agg(
    ipg_present=("query_accession", "size"),
    ipg_has_nuc=("has_nuc", "any"),
).reset_index().rename(columns={"query_accession": "id"})

# też sprawdź po wersji bez sufiksu (gdyby MMseqs / IPG różniły się kropką-wersją)
ipg["q_nover"] = ipg["query_accession"].astype(str).map(strip_ver)
in_ipg_nover = (
    ipg.groupby("q_nover").agg(ipg_present_nover=("q_nover", "size"),
                               ipg_has_nuc_nover=("has_nuc", "any"))
      .reset_index().rename(columns={"q_nover": "id_nover"})
)

# --- 3) Wczytaj CDS i sprawdź dopasowania protein_id ---
cds = pd.read_parquet(ROOT / "data/assemblies/parsed/cds_features.parquet")
cds["protein_id"] = cds["protein_id"].astype(str)
cds["protein_id_nover"] = cds["protein_id"].map(strip_ver)

ids_in_cds_exact = set(cds["protein_id"].unique())
ids_in_cds_nover = set(cds["protein_id_nover"].unique())

df_ids["cds_exact"] = df_ids["id"].isin(ids_in_cds_exact)
df_ids["cds_nover"] = df_ids["id_nover"].isin(ids_in_cds_nover)

# --- 4) Połącz wszystko w jeden raport ---
rep = (
    df_ids
    .merge(in_ipg, on="id", how="left")
    .merge(in_ipg_nover, on="id_nover", how="left")
)

# wypełnij NaN -> False/0
for col in ["ipg_present", "ipg_present_nover"]:
    rep[col] = rep[col].fillna(0).astype(int)
for col in ["ipg_has_nuc", "ipg_has_nuc_nover", "cds_exact", "cds_nover"]:
    rep[col] = rep[col].fillna(False)

# --- 5) Zdefiniuj powód „utraty” dla tych, które nie trafiły do CDS (nawet po nover) ---
def reason(row):
    if row["cds_exact"] or row["cds_nover"]:
        return "OK_in_CDS"
    if row["ipg_present"]==0 and row["ipg_present_nover"]==0:
        return "NO_IPG_HIT"
    if (row["ipg_present"]>0 or row["ipg_present_nover"]>0) and not (row["ipg_has_nuc"] or row["ipg_has_nuc_nover"]):
        return "IPG_NO_NUCLEOTIDE"
    # IPG ma nucleotide, ale w CDS nie ma protein_id => brak w pobranych/parsing
    return "GB_OR_PARSE_MISS"

rep["reason"] = rep.apply(reason, axis=1)

# --- 6) Statystyki ogólne ---
total = len(rep)
ok_in_cds = (rep["reason"]=="OK_in_CDS").sum()
print(f"[SUM] MMseqs ID: {total}")
print(f"[SUM] W CDS (exact/nover): {ok_in_cds} ({ok_in_cds/total:.2%})")

print("\n[REASONS] liczebności:")
print(rep["reason"].value_counts())

print("\n[REASONS by kind] (Top):")
print(rep.pivot_table(index="kind", columns="reason", values="id", aggfunc="count", fill_value=0).sort_values("OK_in_CDS", ascending=False).head(10))

# --- 7) Zrzuty pomocnicze ---
outdir = ROOT / "data/results/debug"
outdir.mkdir(parents=True, exist_ok=True)
rep.to_csv(outdir / "mmseqs_id_flow_report.csv", index=False)

lost = rep[rep["reason"]!="OK_in_CDS"].copy()
lost.to_csv(outdir / "mmseqs_lost_ids.csv", index=False)

print(f"\n[OUT] Raport: {outdir/'mmseqs_id_flow_report.csv'}")
print(f"[OUT] Utracone ID: {outdir/'mmseqs_lost_ids.csv'}")
