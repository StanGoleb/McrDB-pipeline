# Usage

## Before the first run

```bash
cp .env.example .env
```

Then fill in `.env`:

| variable | what it is |
|----------|------------|
| `MGR_ROOT` | the project root that will hold `data/`, `logs/`, `results/`, `tmp/`, `tools/` |
| `NCBI_API_KEY`, `EDIRECT_EMAIL` | NCBI credentials; without a key the fetch stages are rate-limited to a third of the throughput |
| `CONDA_SH` | the file that defines the `conda` shell function, usually `<miniconda>/etc/profile.d/conda.sh` |
| `NR_DB`, `AMRFINDER_DB`, `METGENEDB_DB`, `MOBSUITE_DB`, `EGGNOG_DB`, `GENOMAD_DB`, `METHMM_DB` | local copies of the external reference databases; see `DATA.md` |
| `TNCOMP_FINDER`, `BLAST_BIN` | paths to `TnComp_finder.py` and to the BLAST+ `bin/` directory AMRFinderPlus calls |

`.env` is gitignored and holds a real API key. It must never be committed.

## Running a stage

Every stage is a SLURM batch script and is run **from the repository root**:

```bash
sbatch pipeline/01_run_mmseqs.sh
```

The working directory matters. Each script does `source config.sh` with a
relative path, writes to `logs/` relative to where it was launched, and calls
`python3 jobs/...`. Launching from inside `pipeline/` breaks all three.

Progress goes to `logs/<name>_<jobid>.out` and errors to the matching `.err`.

## Order

The stage numbers give the order. The phases in the README are sequential;
within a phase the stages are independent unless the README says otherwise, so
for example the four `11_annotate_proteins_*` stages can run at the same time.

A full run from stage 01 takes days, most of it in the NCBI fetches (stages 02,
03, 05, 26) and in the protein annotation (stage 11). The fetch stages are
rate-limited by NCBI rather than by the cluster, so giving them more CPUs does
not make them faster.

## Resources

Each script carries its own `#SBATCH` directives. The heaviest are:

| stage | CPUs | memory |
|-------|------|--------|
| `01_run_mmseqs` | 40 | 500 GB |
| `06_parse_nuccore_coex`, `07_extract_mcr_flanks` | | 120 GB |
| `09_annotate_contigs_genomad`, `09_annotate_contigs_mobsuite` | 24 | 120 GB |
| `11_annotate_proteins_metgenedb`, `11_annotate_proteins_methmm` | 24 | 120 GB |
| `17_build_*`, `18_build_sqlite_db` | | 120 GB |
| `23_flankseq_cluster`, `37_flankseq_cluster_levels` | 16 | 64 GB |

Stage 01 is the one that needs a large-memory node: it holds an MMseqs2 index of
nr.

## Checking a stage before moving on

The scripts in `checks/` are read-only, take seconds, and exit non-zero when
something is missing:

```bash
python3 checks/check_stage_outputs.py         # after any stage: did it leave its output
python3 checks/check_stage_outputs.py 23 23b  # or just the stages you ran

python3 checks/check_ipg_completeness.py      # after stage 03
python3 checks/check_nuccore_completeness.py  # after stage 05
python3 checks/check_parse_consistency.py     # after stage 06
```

Running these between stages is what keeps a gap from propagating: a record
missing after stage 03 becomes an unexplained absence in the final database
twenty stages later, and by then the cause is no longer visible.

The three named checks look at contents, and cover three stages. The output
check covers the rest, shallowly: it asks whether each stage's output exists and
is larger than a floor no real run falls below. That catches the case `set -e`
cannot, where a command exits zero having written nothing or written a truncated
file. It is not a substitute for reading the numbers, but it runs in seconds and
turns a silent gap into a stage that fails where it broke.

## Resuming a partial run

The fetch stages are written to be re-runnable. They skip accessions whose
output is already on disk, so a stage killed halfway can be resubmitted and will
pick up where it stopped rather than re-downloading everything.

The annotation stages that shard their input (stage 11, stage 16) work per
batch: if one batch fails, only that batch needs re-running, and the batch id is
in the log filename.

The database build stages (17, 18, 18b, 31) rewrite their output from scratch
every time and can simply be repeated.

## Changing the neighbourhood window

`FLANK_BP` in `config.sh` is how far either side of an mcr gene counts as its
neighbourhood, and it is read by the flank extraction, the orthologue clustering
and the clinker slices alike. Changing it means re-running stage 07 and
everything downstream of it, because the loci themselves change. It is a single
value on purpose: a window that differed between steps would make the numbers
from those steps incomparable.

## Reproducing the published databases

Run stages 01 through 37 in order, with the versions in the README and the
external databases in `DATA.md`. Stage 25 then recomputes every reported number
and figure directly from the finished databases, which is the check that the run
reproduced the published result rather than something close to it.
