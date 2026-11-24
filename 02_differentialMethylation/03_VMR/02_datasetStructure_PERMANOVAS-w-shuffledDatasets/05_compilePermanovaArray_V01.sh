#!/usr/bin/env bash
#SBATCH --job-name=vmr_perm_summary
#SBATCH --partition=regular
#SBATCH --qos=regular
#SBATCH --output=slurm-%j-summary.out
#SBATCH --error=slurm-%j-summary.err
# sbatch --dependency=afterok:<ARRAY_JOB_ID> 05_compilePermanovaArray_V01.sh dmr_sets.tsv vmr_methylation

# DATE:     20261121
# AUTHOR:   MZF
# SCRIPT:   05_compilePermanovaArray_V01.sh
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
set -euo pipefail
[[ $# -eq 2 ]] || { echo 'Usage: sbatch --dependency=afterok:ARRAY_JOB_ID 05_compilePermanovaArray_V01.sh dmr_sets.tsv output_root' >&2; exit 1; }
     SETS=$(realpath "$1")
   ROOT=$(realpath "$2")
   SCRIPTS=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
   Rscript "$SCRIPTS/04_compilePermanova_V02.R" "$SETS" "$ROOT" "$ROOT/summary"
   