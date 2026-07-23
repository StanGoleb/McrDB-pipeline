#!/bin/bash
#SBATCH -J mcrdb_summary
#SBATCH -w hpc2
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH -o logs/summary_%j.out
#SBATCH -e logs/summary_%j.err

# Recomputes every number and figure in SUMMARY.md straight from the databases.
# MCRDB_DATA_DIR must point at a directory holding proteins.sqlite, genomes.sqlite
# and mmseqs_index.sqlite together (the directory the web application mounts).
source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

: "${MCRDB_DATA_DIR:?set MCRDB_DATA_DIR to the directory holding the three .sqlite files}"

python3 jobs/summary_stats.py   "$MCRDB_DATA_DIR" "$MCRDB_DATA_DIR/summary_stats.json"
python3 jobs/summary_figures.py "$MCRDB_DATA_DIR" "docs/figures"
echo "figures in docs/figures, stats in $MCRDB_DATA_DIR/summary_stats.json"
