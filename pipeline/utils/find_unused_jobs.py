#!/usr/bin/env python3
"""
Find scripts in /jobs that are not referenced by any sbatch script in /pipeline.
"""

import os
import re

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
JOBS_DIR = os.path.join(REPO_ROOT, "jobs")
PIPELINE_DIR = os.path.join(REPO_ROOT, "pipeline")


def get_all_job_scripts():
    scripts = []
    for dirpath, _, filenames in os.walk(JOBS_DIR):
        for fname in filenames:
            full_path = os.path.join(dirpath, fname)
            rel_path = os.path.relpath(full_path, REPO_ROOT)
            scripts.append(rel_path)
    return sorted(scripts)


def get_referenced_scripts():
    referenced = set()
    for dirpath, _, filenames in os.walk(PIPELINE_DIR):
        for fname in filenames:
            full_path = os.path.join(dirpath, fname)
            try:
                with open(full_path, "r", encoding="utf-8", errors="ignore") as f:
                    content = f.read()
            except OSError:
                continue
            for match in re.finditer(r"jobs/[\w/.\-]+", content):
                referenced.add(match.group(0))
    return referenced


def main():
    all_scripts = get_all_job_scripts()
    referenced = get_referenced_scripts()

    unused = [s for s in all_scripts if s not in referenced]

    print("Scripts in /jobs not referenced by any pipeline script:\n")
    for script in unused:
        print(f"  {script}")


if __name__ == "__main__":
    main()
