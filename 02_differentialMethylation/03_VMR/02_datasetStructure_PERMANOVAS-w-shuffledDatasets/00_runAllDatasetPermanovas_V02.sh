#!/usr/bin/env bash
#SBATCH --job-name=vmr_perm10
#SBATCH --partition=regular
#SBATCH --qos=regular
#SBATCH --array=0-9%5
#SBATCH --cpus-per-task=1
#SBATCH --output=slurm-%A_%a.out
#SBATCH --error=slurm-%A_%a.err

export PATH="/programs/R-4.4.3/bin:$PATH"
export R_LIBS_USER="/home/mz448/R/x86_64-pc-linux-gnu-library/4.4"

echo "Rscript: $(which Rscript)"
Rscript -e 'library(vegan); library(data.table)'

# DATE:     20261121
# AUTHOR:   MZF
# SCRIPT:   00_runAllDatasetPermanovas_V01.sh
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#          Run ONE dataset per SLURM array task.
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# sbatch 00_runAllDatasetPermanovas_V02.sh dmr_all.tsv dmr_sets.tsv . vmr_methylation
# Run compiler only after all tasks finish successfully (see below).
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
set -euo pipefail

if (( $# != 4 )); then
  echo 'Usage: sbatch 00_runAllDatasetPermanovas_V02.sh dmr_all.tsv dmr_sets.tsv cpg_directory output_root' >&2
  exit 1
fi
: "${SLURM_ARRAY_TASK_ID:?Must be run as a SLURM job array (sbatch --array=0-9%5)}"
DMR=$(realpath "$1")
SETS=$(realpath "$2")
CPG=$(realpath "$3")
OUT="$4"
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
# SCRIPTS=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
SCRIPTS="/local/storage/Projects/ppar_emseq/analysis/011_emseq_pparae_muscle/02_differentialMethylation/03_VMR/scripts/02_datasetStructure_PERMANOVAS-w-shuffledDatasets"

for x in bedtools Rscript; do
  command -v "$x" >/dev/null || { echo "Missing command $x" >&2; exit 1; }
done
[[ -s "$DMR" && -s "$SETS" && -d "$CPG" ]] || { echo 'Required input missing' >&2; exit 1; }

# Take names directly from the authoritative mapping file. Force real to index 0;
# sort the nine pseudomorphs IDs to ensure deterministic indices 1-9.
mapfile -t SHUFFLED < <(awk -F '\t' 'NR>1 && $3!="" && $3!="real" {print $3}' "$SETS" | LC_ALL=C sort -u)
[[ ${#SHUFFLED[@]} -eq 9 ]] || { echo "Expected 9 shuffled sets, found ${#SHUFFLED[@]}" >&2; exit 1; }
DATASETS=(real "${SHUFFLED[@]}")
for ds in "${DATASETS[@]}"; do
  [[ "$ds" == real || "$ds" =~ ^pseudomorphs_[0-9]{2}_[0-9]{2}_[0-9]{2}$ ]] || { echo "Invalid dataset name $ds" >&2; exit 1; }
  n=$(awk -F '\t' -v s="$ds" 'NR>1 && $3==s {n++} END {print n+0}' "$SETS")
  [[ $n -eq 6 ]] || { echo "Expected 6 contrasts for $ds, found $n" >&2; exit 1; }
done
TASK_ID=$SLURM_ARRAY_TASK_ID
(( TASK_ID >= 0 && TASK_ID < ${#DATASETS[@]} )) || { echo "Invalid array task ID $TASK_ID" >&2; exit 1; }
DATASET=${DATASETS[$TASK_ID]}
DIR="$OUT/$DATASET"
mkdir -p "$DIR"
printf 'Task %s/%s processing %s\n' "$TASK_ID" "${#DATASETS[@]}" "$DATASET"
printf 'SLURM job %s; output %s\n' "${SLURM_JOB_ID:-unknown}" "$DIR"

bash "$SCRIPTS/01_compileDatasetVMRs_V01.sh" "$DMR" "$SETS" "$DATASET" "$DIR"
METHDIR="$DIR/methylation"
bash "$SCRIPTS/02_calculateMethylation_V09.sh" "$DATASET" "$DIR/vmr_${DATASET}.bed" "$CPG" "$METHDIR" "$SCRIPTS"
Rscript "$SCRIPTS/03_PERMANOVA_V03.R" "$DATASET" "$METHDIR/vmr.${DATASET}.morph_and_sample_observed.tsv" "$DIR/permanova"
printf 'Completed task %s: %s\n' "$TASK_ID" "$DATASET"
