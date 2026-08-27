#!/bin/bash
#SBATCH -J bigscape
#SBATCH -w hpc1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH -o logs/bigscape_%j.out
#SBATCH -e logs/bigscape_%j.err

# BiG-SCAPE over the mcr neighbourhoods, as a cross-check on our own grouping.
#
# Stages 23/23b group loci by shared sequence clusters compared with a Jaccard
# index. BiG-SCAPE answers the same question with a published metric: it reduces
# each locus to its Pfam domain composition and combines a Jaccard index on
# shared domains, an adjacency index on their order, and domain sequence
# similarity, then cuts the resulting network into families. Running it on the
# same loci says whether our grouping agrees with the established method, and in
# particular whether the ordering component we lack changes the answer.
#
# Input is the per-representative GenBank slices stage 24 already cuts, which are
# the right format: annotated CDS in a windowed record.
#
# BiG-SCAPE is not installed here, so this builds its own virtualenv and fetches
# the Pfam database on first run. Both are cached under $BIGSCAPE_HOME for reuse.

source config.sh && source "$CONDA_SH"
conda activate mgr
set -e

BS_HOME="$MGR_ROOT/tools/bigscape"
BS_IN="$MGR_ROOT/data/results/bigscape/input"
BS_OUT="$MGR_ROOT/data/results/bigscape/out"
mkdir -p "$BS_HOME" "$BS_IN" "$BS_OUT"

# --- gather the loci -------------------------------------------------------
# One GenBank per representative, flattened out of the per-group directories.
echo "[$(date)] collecting locus records"
find "$MGR_ROOT/data/results/clinker_groups" -name '*.gb' -type f \
  | while read -r f; do
      g=$(basename "$(dirname "$f")")
      cp -n "$f" "$BS_IN/${g}_$(basename "$f")" 2>/dev/null || true
    done
echo "[$(date)] $(ls "$BS_IN" | wc -l) records in $BS_IN"

# --- environment -----------------------------------------------------------
if [ ! -x "$BS_HOME/venv/bin/bigscape" ]; then
  echo "[$(date)] creating the BiG-SCAPE virtualenv"
  python3 -m venv "$BS_HOME/venv"
  "$BS_HOME/venv/bin/pip" install --quiet --upgrade pip
  "$BS_HOME/venv/bin/pip" install --quiet bigscape || {
      echo "pip install failed; falling back to the GitHub release"
      git clone --depth 1 https://github.com/medema-group/BiG-SCAPE.git "$BS_HOME/src"
      "$BS_HOME/venv/bin/pip" install --quiet "$BS_HOME/src"
  }
fi
export PATH="$BS_HOME/venv/bin:$PATH"
bigscape --version || true

# --- Pfam ------------------------------------------------------------------
if [ ! -f "$BS_HOME/pfam/Pfam-A.hmm.h3i" ]; then
  echo "[$(date)] fetching Pfam-A"
  mkdir -p "$BS_HOME/pfam"
  curl -sSL -o "$BS_HOME/pfam/Pfam-A.hmm.gz" \
    https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz
  gunzip -f "$BS_HOME/pfam/Pfam-A.hmm.gz"
  hmmpress "$BS_HOME/pfam/Pfam-A.hmm"
fi

# --- run -------------------------------------------------------------------
echo "[$(date)] running BiG-SCAPE"
bigscape cluster \
  --inputdir "$BS_IN" \
  --outputdir "$BS_OUT" \
  --pfam-path "$BS_HOME/pfam/Pfam-A.hmm" \
  --cores "$SLURM_CPUS_PER_TASK" \
  --mix --no-classify \
  || bigscape \
       -i "$BS_IN" -o "$BS_OUT" \
       --pfam_dir "$BS_HOME/pfam" \
       -c "$SLURM_CPUS_PER_TASK" \
       --mix --no_classify --mibig

echo "[$(date)] done: $BS_OUT"
