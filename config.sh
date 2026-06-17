#!/bin/bash
# Single config for the MCRDB pipeline.
# Every stage is run FROM THE REPO ROOT and does, near the top:  source config.sh
# Real values live in .env (gitignored); copy .env.example -> .env and edit.
set -a
[ -f "$(dirname "${BASH_SOURCE[0]}")/.env" ] && . "$(dirname "${BASH_SOURCE[0]}")/.env"
set +a

# --- project layout ---
: "${MGR_ROOT:?set MGR_ROOT in .env}"          # root holding data/, logs/, results/, tmp/, tools/
export DATA="$MGR_ROOT/data"
export RESULTS="$DATA/results"
export LOGS="$MGR_ROOT/logs"
export TMP="$MGR_ROOT/tmp"
export TOOLS="$MGR_ROOT/tools"

# --- conda ---  (sourced as:  source "$CONDA_SH"; conda activate <env>)
export CONDA_SH="${CONDA_SH:-$HOME/miniconda3/etc/profile.d/conda.sh}"

# --- NCBI credentials (eutils / edirect) ---
export NCBI_API_KEY EDIRECT_EMAIL

# --- external reference databases / tool paths (override in .env) ---
export NR_DB AMRFINDER_DB METGENEDB_DB MOBSUITE_DB EGGNOG_DB GENOMAD_DB METHMM_DB
export TNCOMP_FINDER BLAST_BIN
