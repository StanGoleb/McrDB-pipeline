#!/bin/bash
# Single config for the MCRDB pipeline. Every stage sources it.
# Real values live in .env (gitignored); copy .env.example -> .env and edit.
set -a
[ -f "$(dirname "${BASH_SOURCE[0]}")/.env" ] && . "$(dirname "${BASH_SOURCE[0]}")/.env"
set +a

# --- project layout ---
: "${MCRDB_ROOT:?set MCRDB_ROOT in .env}"      # root holding data/, logs/, results/, tmp/, tools/
export DATA="$MCRDB_ROOT/data"
export RESULTS="$DATA/results"
export LOGS="$MCRDB_ROOT/logs"
export TMP="$MCRDB_ROOT/tmp"
export TOOLS="$MCRDB_ROOT/tools"

# --- conda ---  (one environment for the whole pipeline, see environment.yml)
export CONDA_SH="${CONDA_SH:-$HOME/miniconda3/etc/profile.d/conda.sh}"
export CONDA_ENV="${CONDA_ENV:-mcrdb_env}"

# --- NCBI credentials (eutils / edirect) ---
export NCBI_API_KEY EDIRECT_EMAIL

# The mcr reference proteins: the query set for the nr search and the target
# set for the family call.
export MCR_REFERENCE="${MCR_REFERENCE:-$DATA/results/AllVs116/ref116_proteins.fasta}"

# --- external reference databases / tool paths (override in .env) ---
export NR_DB AMRFINDER_DB METGENEDB_DB MOBSUITE_DB EGGNOG_DB GENOMAD_DB METHMM_DB
export TNCOMP_FINDER BLAST_BIN

# How far either side of an mcr gene counts as its neighbourhood. 10 kb
# contains the composite transposon that carries mcr-1 (ISApl1-mcr-1-pap2-ISApl1,
# about 2.6 kb) plus the context around it.
export FLANK_BP=${FLANK_BP:-10000}

# Stop a stage that cannot find an input instead of letting it write a
# truncated output that the next stage would silently accept.
require() {
  local f missing=0
  for f in "$@"; do
    [ -e "$f" ] || { echo "[$(basename "${BASH_SOURCE[1]:-stage}")] missing input: $f" >&2; missing=1; }
  done
  [ "$missing" -eq 0 ] || exit 1
}
export -f require
