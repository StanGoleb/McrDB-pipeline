#!/usr/bin/env python3
import os
"""
Splits nuccore_proteins.faa into files of MAX_PROTEINS sequences, then divides
the file list into N_PARTS lists, one per array task.
"""

import math
from pathlib import Path

ROOT         = Path(os.environ["MCRDB_ROOT"])
INPUT_FAA    = ROOT / "data/assemblies/parsed_coex/nuccore_proteins.faa"
OUT_DIR      = ROOT / "data/assemblies/split_10k_coex"
BATCH_DIR    = OUT_DIR / "batch_files"
MAX_PROTEINS = 10_000
N_PARTS      = 12

BATCH_DIR.mkdir(parents=True, exist_ok=True)

print(f"[INFO] input:  {INPUT_FAA}")
print(f"[INFO] output: {BATCH_DIR}")
print(f"[INFO] up to {MAX_PROTEINS} proteins per file, {N_PARTS} parts")

# ── Krok 1: split FAA ──────────────────────────────────────────────────────
batch_files = []
part_num    = 0
count       = 0
out_f       = None

with INPUT_FAA.open() as fh:
    for line in fh:
        if line.startswith(">"):
            if count % MAX_PROTEINS == 0:
                if out_f:
                    out_f.close()
                part_num += 1
                out_path = BATCH_DIR / f"nuccore_proteins.part_{part_num:03d}.faa"
                out_f = out_path.open("w")
                batch_files.append(out_path)
            count += 1
        if out_f:
            out_f.write(line)

if out_f:
    out_f.close()

print(f"[INFO] {len(batch_files):,} batch files, {count:,} proteins in total")

# ── Krok 2: all_batches.txt ────────────────────────────────────────────────
all_batches_file = OUT_DIR / "all_batches.txt"
with all_batches_file.open("w") as f:
    for p in batch_files:
        f.write(str(p) + "\n")
print(f"[INFO] Zapisano {all_batches_file}")

# ── Krok 3: list_part_XX ──────────────────────────────────────────────────
chunk_size = math.ceil(len(batch_files) / N_PARTS)
for i in range(N_PARTS):
    chunk    = batch_files[i * chunk_size : (i + 1) * chunk_size]
    out_path = OUT_DIR / f"list_part_{i:02d}"
    with out_path.open("w") as f:
        for p in chunk:
            f.write(str(p) + "\n")
    print(f"[INFO] list_part_{i:02d}: {len(chunk):,} files")

print("[DONE] split complete")
