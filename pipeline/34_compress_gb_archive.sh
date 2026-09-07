#!/bin/bash
#SBATCH -J compress_gb_archive
#SBATCH -n 16
#SBATCH --mem=8G
#SBATCH -w hpc1
#SBATCH -o logs/compress_gb_archive_%j.out
#SBATCH -e logs/compress_gb_archive_%j.err
#
# The GenBank records are plain text and are only read when the CDS table is
# rebuilt. gzip replaces one file at a time, so the job never needs headroom
# beyond a single file; the parser reads .gb and .gb.gz alike.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

require "$DATA/nuccore"
df -h "$DATA" | tail -1
find "$DATA/nuccore" -name '*.gb' -type f -print0 | xargs -0 -P 16 -n 50 gzip -6 --
df -h "$DATA" | tail -1
du -sh "$DATA/nuccore"
