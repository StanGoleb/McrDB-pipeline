#!/usr/bin/env python3
"""
Group IPG dedup v5 rows by assembly (preferred) or nucleotide when assembly is missing,
print groups (size >= 2) to stdout and write the same output to a specified file.

Usage:
python3 jobs/group_by_assembly_or_nucleotide.py /path/to/ipg_dedup_v5_w_meta.csv /path/to/output_file.txt

No other files are written. Output directory will be created if necessary.
"""
import sys
from pathlib import Path
import pandas as pd

def norm_val(x):
    if pd.isna(x):
        return ""
    s = str(x).strip()
    if s.upper() in ("", "NA", "N/A", "NONE", "NULL"):
        return ""
    return s

def build_report(df):
    out_lines = []
    printed = 0
    # group and print groups with size >= 2
    groups = df.groupby(["group_kind", "group_id"])
    for (kind, gid), group in sorted(groups, key=lambda x: (-len(x[1]), x[0])):
        if len(group) < 2:
            continue
        printed += 1
        header = f"Group #{printed}: kind={kind} id={gid} size={len(group)}"
        sep = "=" * len(header)
        out_lines.append(sep)
        out_lines.append(header)
        out_lines.append(sep)
        # drop helper cols before printing
        g = group.drop(columns=["assembly_n", "nucleotide_n", "group_kind", "group_id"], errors='ignore')
        # convert group to string and append
        out_lines.append(g.to_string(index=False))
        out_lines.append("")  # blank line
    if printed == 0:
        out_lines.append("No groups found with at least 2 rows sharing the same assembly or nucleotide.")
    else:
        out_lines.append(f"Printed {printed} groups.")
    return "\n".join(out_lines)

def main():
    if len(sys.argv) != 3:
        print("Usage: python3 jobs/group_by_assembly_or_nucleotide.py /path/to/ipg.csv /path/to/output.txt", file=sys.stderr)
        sys.exit(2)

    ipg_path = Path(sys.argv[1])
    out_path = Path(sys.argv[2])

    if not ipg_path.exists():
        print(f"Missing IPG CSV: {ipg_path}", file=sys.stderr)
        sys.exit(1)

    df = pd.read_csv(ipg_path, dtype=str, keep_default_na=False)
    # ensure columns exist
    for c in ("assembly", "nucleotide"):
        if c not in df.columns:
            df[c] = ""

    df = df.copy()
    df["assembly_n"] = df["assembly"].map(norm_val)
    df["nucleotide_n"] = df["nucleotide"].map(norm_val)

    # compute group key: prefer assembly, else nucleotide, else skip
    def key_fn(r):
        if r["assembly_n"]:
            return ("ASM", r["assembly_n"])
        if r["nucleotide_n"]:
            return ("NT", r["nucleotide_n"])
        return (None, None)

    keys = df.apply(key_fn, axis=1, result_type="expand")
    df["group_kind"] = keys[0]
    df["group_id"] = keys[1]

    # keep only rows with a valid location key
    df_loc = df[df["group_kind"].notnull()].copy()

    report = build_report(df_loc)

    # print to stdout
    print(report)

    # ensure output directory exists and write file
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(report)

if __name__ == "__main__":
    main()
