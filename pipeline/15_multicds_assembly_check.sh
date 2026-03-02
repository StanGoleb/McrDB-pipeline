#!/bin/bash
#SBATCH -J assembly_check
#SBATCH -n 12
#SBATCH --mem=64G
#SBATCH -o logs/15_assembly_check_%j.out
#SBATCH -e logs/15_assembly_check_%j.err
#SBATCH -w hpc1

# Minimal launcher: define input and output paths here, then call the .py script with those args.
# Adjust IPG_IN and OUTDIR as needed.

source /nfs/users/sgol/miniconda3/etc/profile.d/conda.sh
conda activate mgr

IPG_IN="data/ipg/meta/ipg_dedup_v5_w_meta.csv"
OUTDIR="/data/nuccore/meta"
mkdir -p "${OUTDIR}"
OUTFILE="${OUTDIR}/assembly_groups.txt"

echo "Running assembly grouping:"
echo "  IPG input: ${IPG_IN}"
echo "  Output:    ${OUTFILE}"
python3 jobs/multicds_assembly_check.py "${IPG_IN}" "${OUTFILE}"

echo "Done."
