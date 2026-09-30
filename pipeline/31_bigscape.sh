#!/bin/bash
#SBATCH -J bigscape
#SBATCH -w hpc1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH -o logs/bigscape_%j.out
#SBATCH -e logs/bigscape_%j.err
#
# The same loci grouped by a published metric, as a cross-check. BiG-SCAPE
# reduces each locus to its Pfam domain composition and combines a Jaccard index
# on shared domains, an adjacency index on their order and domain sequence
# similarity; stage 28 has no ordering component, so this says whether that
# changes the answer.
#
# Input is the locus slices stage 29 cuts. BiG-SCAPE is not in the pipeline
# environment: it builds its own virtualenv and fetches Pfam on first run, both
# cached under tools/bigscape.
source config.sh && source "$CONDA_SH"
conda activate "$CONDA_ENV"
set -euo pipefail

BS_HOME="$TOOLS/bigscape"
BS_IN="$RESULTS/bigscape/input"
BS_OUT="$RESULTS/bigscape/out"
require "$RESULTS/clinker_groups"
mkdir -p "$BS_HOME" "$BS_IN" "$BS_OUT"

find "$RESULTS/clinker_groups" -name '*.gb' -type f | while read -r f; do
  cp -n "$f" "$BS_IN/$(basename "$(dirname "$f")")_$(basename "$f")" 2>/dev/null || true
done
echo "records: $(ls "$BS_IN" | wc -l)"

if [ ! -x "$BS_HOME/venv/bin/bigscape" ]; then
  python3 -m venv "$BS_HOME/venv"
  "$BS_HOME/venv/bin/pip" install --quiet --upgrade pip
  "$BS_HOME/venv/bin/pip" install --quiet bigscape
fi
export PATH="$BS_HOME/venv/bin:$PATH"

if [ ! -f "$BS_HOME/pfam/Pfam-A.hmm.h3i" ]; then
  mkdir -p "$BS_HOME/pfam"
  curl -sSL -o "$BS_HOME/pfam/Pfam-A.hmm.gz" \
    https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz
  gunzip -f "$BS_HOME/pfam/Pfam-A.hmm.gz"
  hmmpress "$BS_HOME/pfam/Pfam-A.hmm"
fi

bigscape cluster --inputdir "$BS_IN" --outputdir "$BS_OUT" \
  --pfam-path "$BS_HOME/pfam/Pfam-A.hmm" --cores "${SLURM_CPUS_PER_TASK:-16}" \
  --mix --no-classify
