# Data

None of the pipeline data is stored in git - it is hundreds of GB and almost
all of it is reproducible from NCBI by re-running the pipeline. This file
records the layout, the external databases you must provide, and how to
regenerate everything.

## Footprint (under `$MGR_ROOT/data`, approximate)

| path | size | nature |
|------|------|--------|
| `data/assemblies/` | ~214 GB | raw NCBI assemblies (re-downloadable) |
| `data/results/` | ~146 GB | annotation + alignment outputs (re-creatable) |
| `data/mmseqs/` | ~1.6 GB | MMseqs2 indexes / search results |
| `data/nuccore/` | large | fetched GenBank records (`gb/`, `gb_coex/`) |
| `data/ipg/` | <0.1 GB | IPG raw + deduped tables |

Everything above is gitignored. Regenerate by running the pipeline from stage 01.

## External reference databases (provide via `.env`)

These are large third-party databases, not produced here. Point the matching
`.env` variable at your local copy:

| variable | tool / source |
|----------|---------------|
| `NR_DB` | NCBI nr, as an MMseqs2 database |
| `AMRFINDER_DB` | AMRFinderPlus database |
| `METGENEDB_DB` | MetGeneDB (MMseqs2 database) |
| `MOBSUITE_DB` | MOB-suite database |
| `EGGNOG_DB` | eggNOG-mapper database |
| `GENOMAD_DB` | geNomad database |
| `METHMM_DB` | MetHMM profile HMM |
| `TNCOMP_FINDER` | path to `TnComp_finder.py` |
| `BLAST_BIN` | NCBI BLAST+ `bin/` (used by AMRFinderPlus) |

## Final artifacts (what the web app consumes)

| produced at | file | used as |
|-------------|------|---------|
| stage 17/18 | `data/results/extracted_metadata/*.parquet` | protein metadata |
| stage 18 | `data/results/genomes/genomes_*.sqlite` | genome / contig / annotation DB |
| stage 18b | refactored proteins SQLite (`refactor_transform.py`) | the app's `proteins.sqlite` |

These small finals (a few GB total) are the only outputs worth backing up
directly (e.g. an rsync snapshot); the multi-hundred-GB inputs are best
regenerated rather than backed up.

## Regenerating from scratch

1. `cp .env.example .env` and fill in `MGR_ROOT`, NCBI credentials, and every
   `*_DB` path; create the conda envs (see README).
2. Run `pipeline/01_*` .. `pipeline/18b_*` in order from the repo root (SLURM:
   `sbatch pipeline/NN_*.sh`), running the matching `checks/` script after
   stages 03, 05 and 06.
3. The IPG-level dedup (`ipg_dedup`) and the final refactored databases are
   rebuilt deterministically; see the dedup section in the README.
