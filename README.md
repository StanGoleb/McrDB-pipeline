# McrDB-pipeline

## Dedup scripts (`jobs/`)

Below is a summary of every deduplication-related script located in the `jobs/` directory: what data they read, which columns they use as deduplication keys, and what files they produce.

---

### `jobs/dedup_ipg.py`

| | |
|---|---|
| **Input** | `data/ipg/raw/ipg_full.parquet` |
| **Dedup keys** | `(asm_core, organism, strain, start, stop, strand)` |
| **Strategy** | Records are first sorted so that RefSeq nucleotides (accession contains `_`) are preferred over INSDC entries. `drop_duplicates(keep="first")` is then applied on the key tuple, so RefSeq rows win when a conflict exists. `asm_core` is derived by splitting the `assembly` column on `_` and taking the second part. |
| **Outputs** | `data/ipg/dedup/ipg_dedup.parquet` <br> `data/ipg/dedup/ipg_dedup.csv` |
| **Log** | `logs/dedup_ipg.log` |

---

### `jobs/dedup_ipg_v2.py`

| | |
|---|---|
| **Input** | `data/ipg/raw/ipg_full.parquet` |
| **Dedup keys** | `(asm_core, organism, strain, start, stop, strand)` |
| **Strategy** | Same RefSeq-preference sort as v1. **Key difference from v1:** deduplication is applied **only** to rows where `asm_core` is not null; rows that have no assembly value are kept as-is and concatenated back without deduplication. This prevents incorrectly collapsing records that lack an assembly identifier. |
| **Outputs** | `data/ipg/dedup/ipg_dedup_v2.parquet` |

---

### `jobs/extract_dedup_seqs.py`

This script is downstream of deduplication — it reads an already-deduplicated parquet and extracts the corresponding protein sequences from a local FASTA file.

| | |
|---|---|
| **Input** | `data/ipg/dedup/ipg_dedup_v5.parquet` — column `protein` (unique accessions are extracted) <br> `data/assemblies_3101/parsed/nuccore_proteins.faa` — local FASTA to pull sequences from |
| **Dedup keys** | N/A — reads already-deduplicated data; uniqueness is enforced with `set()` on the `protein` column |
| **Outputs** | `data/results/AllVsAll/filtered_proteins.ids` — one protein accession per line <br> `data/results/AllVsAll/filtered_proteins.fasta` — sequences matched from the local FASTA <br> `data/results/AllVsAll/missing_filtered_proteins.ids` — accessions not found in the local FASTA |

---

## Pipeline steps 12–13 (`pipeline/`)

These three SLURM batch scripts form a chain. Steps **13a** and **13b** both depend on the output of step **12** and can be run in parallel with each other.

```
ipg_dedup_v5.parquet + gb_3101/
            │
            ▼
  12_build_protein_database.sh
            │
            ▼
      proteins.parquet
       ┌────┴─────────────────┐
       ▼                      ▼
13_build_sqlite_db.sh  13_build_api_files.sh
       │                      │
       ▼                      ▼
 proteins.sqlite       api/map_counts.json
                       api/family_index.json
```

---

### `pipeline/12_build_protein_database.sh`

Calls `jobs/build_protein_database.py`.

| | |
|---|---|
| **SLURM resources** | 12 CPUs, 64 GB RAM |
| **Inputs** | `data/ipg/dedup/ipg_dedup_v5.parquet` — deduplicated protein records <br> `data/nuccore/gb_3101/` — directory of GenBank (`.gb`) files with source-feature metadata |
| **What it does** | Joins each IPG protein record with the GenBank `source` feature of its nucleotide accession (organism, strain, country, isolation source, host, plasmid, dates, etc.). Extracts `mcr_family` and `mcr_subfamily` from the `product_name` field via regex. Assigns a new UUID `protein_id` to every row. Leaves `pident`, `qcov`, `protein_sequence`, and `query_sequence` as `None` (to be filled downstream). |
| **Output** | `data/results/extracted_metadata/proteins.parquet` |

---

### `pipeline/13_build_sqlite_db.sh`

Calls `jobs/build_sqlite_db.py`. **Requires the output of step 12.**

| | |
|---|---|
| **SLURM resources** | 4 CPUs, 32 GB RAM |
| **Input** | `data/results/extracted_metadata/proteins.parquet` ← produced by step 12 |
| **What it does** | Loads the parquet into a SQLite `proteins` table and creates indexes on `protein_id` (unique), `mcr_family`, `mcr_subfamily`, `country`, `pident`, and `qcov` for fast API queries. |
| **Output** | `data/results/extracted_metadata/proteins.sqlite` ✅ |

> ⚠️ **Does NOT produce `search_index.json`.**

---

### `pipeline/13_build_api_files.sh`

Calls `jobs/build_api_files.py`. **Requires the output of step 12.** Can run in parallel with `13_build_sqlite_db.sh`.

| | |
|---|---|
| **SLURM resources** | 4 CPUs, 16 GB RAM |
| **Input** | `data/results/extracted_metadata/proteins.parquet` ← produced by step 12 |
| **What it does** | Builds two JSON summaries from the parquet: <br>• `map_counts.json` — nested `country → mcr_family → mcr_subfamily → count` for map visualisation <br>• `family_index.json` — `mcr_family → mcr_subfamily → [{protein_id, pident, qcov}]` list for browsing by family |
| **Outputs** | `data/results/extracted_metadata/api/map_counts.json` <br> `data/results/extracted_metadata/api/family_index.json` |

> ⚠️ **Does NOT produce `search_index.json` or `proteins.sqlite`.**

---

### Summary table

| Script | Depends on | Produces | `proteins.sqlite`? | `search_index.json`? |
|---|---|---|:---:|:---:|
| `12_build_protein_database.sh` | `ipg_dedup_v5.parquet`, GenBank files | `proteins.parquet` | ❌ | ❌ |
| `13_build_sqlite_db.sh` | `proteins.parquet` (step 12) | `proteins.sqlite` | ✅ | ❌ |
| `13_build_api_files.sh` | `proteins.parquet` (step 12) | `map_counts.json`, `family_index.json` | ❌ | ❌ |

`search_index.json` is not produced by any of these three scripts.

---

### `jobs/test_dedup_cds.py`

Debug / analysis script — reads the deduplicated IPG table and prints a report of contigs that have 3–5 associated CDS entries. **Does not write any output files.**

| | |
|---|---|
| **Input** | `data/ipg/dedup/ipg_dedup.parquet` (output of `dedup_ipg.py`) |
| **Dedup keys** | N/A — analysis only; groups records by `nucleotide` and filters groups whose size is in `{3, 4, 5}` |
| **Outputs** | Printed to stdout only |