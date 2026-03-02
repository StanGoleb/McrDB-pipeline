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

### `jobs/test_dedup_cds.py`

Debug / analysis script — reads the deduplicated IPG table and prints a report of contigs that have 3–5 associated CDS entries. **Does not write any output files.**

| | |
|---|---|
| **Input** | `data/ipg/dedup/ipg_dedup.parquet` (output of `dedup_ipg.py`) |
| **Dedup keys** | N/A — analysis only; groups records by `nucleotide` and filters groups whose size is in `{3, 4, 5}` |
| **Outputs** | Printed to stdout only |