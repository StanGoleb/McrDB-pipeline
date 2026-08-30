# Changelog

Dated entries, newest first. Anything that changes what the pipeline produces or
what a number means belongs here; edits to wording do not.

## 2026-08-30

### Fixed

- **An mcr gene with no protein id turned a whole chromosome into a
  neighbourhood** (`jobs/flank_proteins_from_gb.py`). A CDS with no
  `protein_id` qualifier reads as the empty string, and 26 mcr genes have no id,
  so the empty string entered the set of ids to look for and every unlabelled
  gene on those contigs became an mcr centre of its own. Sixteen chromosomes
  contributed 26,907 of 322,300 flanking proteins, 9.2 percent of the clustering
  input, as whole-replicon gene sets. Corrected, the clustering gives 6,770
  orthologue groups at 50 percent identity rather than 14,097, and the grouping
  5,887 arrangements over 1,268 groups rather than 6,109 over 1,304.
- The same empty id centred the clinker slices on the wrong gene in
  `jobs/make_group_clinker.py`. Figures for the nine groups holding an affected
  contig need regenerating with stage 24.
- `docs/threshold_sweep.tsv` recomputed. The table in the results tree was
  started an hour before stage 23 rewrote its input, so it described the
  previous neighbourhood window.

### Added

- **Stage 37**, the orthologue clustering at 60, 70, 80 and 90 percent identity.
  Stage 23 clusters once at 50, which is one answer to a question the reader
  should be able to vary; the application colours its gene neighbourhood
  drawings by whichever level is chosen.
- `checks/check_stage_outputs.py`. Three stages had a completeness check and
  forty-eight had none, so a stage that wrote nothing still reported success. It
  asks, per stage, whether the output exists and clears a floor no real run falls
  below.
- `docs/usage.md`, `docs/output.md`, `CITATIONS.md`, `README.pl.md` and the
  pipeline diagram in `docs/figures/fig27_pipeline.png`.

### Changed

- Every stage script sets `set -e`. Thirty-eight did not, so a command failing
  part way through left the rest of the script running on what it had produced.
- Stages 01 and 10 write their logs to `logs/` like the others.
- The README carries the parameters beside the stages, and the software versions
  the published results were produced with.
