#!/bin/bash
#SBATCH -J compress_gb_archive
#SBATCH -n 16
#SBATCH --mem=8G
#SBATCH -o logs/compress_gb_archive_%j.out
#SBATCH -e logs/compress_gb_archive_%j.err
#SBATCH -w hpc1

# Compress the archived GenBank records in place.
#
# data/nuccore/gb_coex holds ~288 GB of GenBank flat files that are only read
# when the CDS table is rebuilt (stage 06). They are plain text and compress
# about 3x, so gzipping them reclaims roughly 190 GB without losing anything.
# gzip replaces each file atomically one at a time, so the job never needs
# headroom beyond a single file - which matters here, the volume is full.
#
# jobs/parse_nuccore_coex.py reads .gb and .gb.gz alike, so stage 06 keeps
# working against the compressed archive.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

GB_DIR="$DATA/nuccore/gb_coex"
echo "[$(date)] compressing $GB_DIR"
df -h "$DATA" | tail -1

find "$GB_DIR" -name '*.gb' -type f -print0 \
  | xargs -0 -P 16 -n 50 gzip -6 --

echo "[$(date)] done"
df -h "$DATA" | tail -1
du -sh "$GB_DIR"
