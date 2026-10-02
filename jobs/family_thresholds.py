#!/usr/bin/env python3
"""Derive the per-family identity threshold a candidate has to clear.

The rule, as the results state it: the threshold comes from the spread of the
real records of a family, and never falls below that family's similarity to the
closest family that is not its own. The first half says what members of this
family actually look like; the second stops a threshold from reaching into the
neighbouring family and claiming its records.

    threshold = max(lower edge of the family's own records,
                    identity to the closest other family's reference)

"Lower edge" is the argument. --statistic min takes the lowest identity any
real record has, minus a margin so that record itself still passes. --statistic
p1 takes the 1st percentile, which does the same job without letting a single
outlier set the number; on a family of a dozen records the two are the same
thing, on a family of twelve thousand they are not.

A family is only as good as its record count: with two or three records neither
statistic means much, and --min-records marks those rather than hiding them.

Inputs are the protein table, for the records, and the reference homology
matrix, for the floor. Writes JSON keyed by family.

Usage:
  python3 jobs/family_thresholds.py proteins.sqlite homologyMatrix.json out.json
          [--statistic min|p1] [--margin 0.5] [--min-records 20]
"""
import argparse
import json
import sqlite3
import sys

import numpy as np


def closest_other_family(matrix_path):
    """For each family, its identity to the nearest reference of another family."""
    d = json.load(open(matrix_path))
    fams, mat = d["families"], d["famMatrix"]
    out = {}
    for i, f in enumerate(fams):
        vals = [(mat[i][j], fams[j]) for j in range(len(fams)) if j != i]
        if vals:
            v, who = max(vals)
            out[f] = (float(v), who)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("db")
    ap.add_argument("matrix")
    ap.add_argument("out")
    ap.add_argument("--statistic", choices=("min", "p1"), default="min")
    ap.add_argument("--margin", type=float, default=0.5,
                    help="subtracted from the lower edge so the record that sets it still passes")
    ap.add_argument("--min-records", type=int, default=20,
                    help="below this a family's threshold rests on too few records to trust")
    a = ap.parse_args()

    floor = closest_other_family(a.matrix)
    con = sqlite3.connect(a.db)
    # The spread has to be measured against the family's own references. A
    # record whose closest reference belongs to a different family is not
    # reporting how far a member of this family can sit from it - it is
    # reporting a distance to somewhere else entirely, and letting it set the
    # lower edge drags the threshold down by the width of the gap between two
    # families. There is exactly one such record in this dataset, annotated
    # mcr-1 with its closest reference in mcr-6, and left in it moves the mcr-1
    # threshold from 92.0 to 81.1.
    rows = con.execute(
        "SELECT src_mcr_family, mcrdb_closest_pident FROM proteins "
        "WHERE src_mcr_family IS NOT NULL AND src_mcr_family <> 'missing' "
        "AND mcrdb_closest_pident IS NOT NULL "
        "AND src_mcr_family = mcrdb_closest_family").fetchall()
    disagree = con.execute(
        "SELECT COUNT(*) FROM proteins WHERE src_mcr_family <> 'missing' "
        "AND mcrdb_closest_family IS NOT NULL "
        "AND src_mcr_family <> mcrdb_closest_family").fetchone()[0]
    if disagree:
        print(f"[INFO] {disagree} record(s) whose closest reference is in another "
              f"family, left out of the spread\n")

    per = {}
    for fam, pid in rows:
        per.setdefault(fam, []).append(float(pid))

    thresholds, report = {}, []
    for fam in sorted(per, key=lambda f: -len(per[f])):
        v = np.array(per[fam])
        edge = (v.min() if a.statistic == "min" else float(np.percentile(v, 1))) - a.margin
        fl, who = floor.get(fam, (0.0, "-"))
        thr = round(max(edge, fl), 1)
        thresholds[fam] = thr
        report.append((fam, len(v), round(edge, 1), round(fl, 1), who, thr,
                       "floor" if fl > edge else "spread",
                       "" if len(v) >= a.min_records else f"only {len(v)} records"))

    json.dump(thresholds, open(a.out, "w"), indent=1)

    print(f"statistic={a.statistic}  margin={a.margin}\n")
    print(f"{'family':<9}{'n':>7}{'edge':>8}{'floor':>8}{'vs':>8}{'threshold':>11}  set by   note")
    for fam, n, edge, fl, who, thr, by, note in report:
        print(f"{fam:<9}{n:>7,}{edge:>8.1f}{fl:>8.1f}{who:>8}{thr:>11.1f}  {by:<8} {note}")
    print(f"\nwritten to {a.out}")


if __name__ == "__main__":
    sys.exit(main())
