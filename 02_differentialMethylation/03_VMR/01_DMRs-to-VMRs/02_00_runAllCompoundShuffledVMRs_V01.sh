#!/usr/bin/env bash
# DATE: 20261122
# AUTHOR: MZF
# SCRIPT: 02_00_runAllCompoundShuffledVMRs_V01.sh
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL: Execute compound shuffled VMR compilation, membership, and UpSet
#       classification for all nine balanced pseudo-morph datasets.
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# USAGE: bash 06_00_runAllCompoundShuffledVMRs_V01.sh dmr_all.tsv output_root [plot_root]
# All 54 MethyLasso comparisons must already be present in dmr_all.tsv.
# Requires: bedtools, Rscript, data.table, ggplot2, ComplexUpset.
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
set -euo pipefail

IN_TSV="${1:-}"
OUT_ROOT="${2:-}"
PLOT_ROOT="${3:-}"
if [[ -z "$IN_TSV" || -z "$OUT_ROOT" ]]; then
  echo "Usage: bash $0 dmr_all.tsv output_root [plot_root]" >&2
  exit 1
fi
[[ -f "$IN_TSV" ]] || { echo "ERROR: input file not found: $IN_TSV" >&2; exit 1; }

# Use absolute input path, since the script may be called from another directory.
IN_TSV="$(realpath "$IN_TSV")"
mkdir -p "$OUT_ROOT"
OUT_ROOT="$(cd "$OUT_ROOT" && pwd)"
if [[ -z "$PLOT_ROOT" ]]; then
  PLOT_ROOT="${OUT_ROOT}/plots"
fi
mkdir -p "$PLOT_ROOT"
PLOT_ROOT="$(cd "$PLOT_ROOT" && pwd)"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMPILE_SCRIPT="${SCRIPT_DIR}/02_01_compileCompoundShuffledVMRs_V02.sh"
DATABASE_SCRIPT="${SCRIPT_DIR}/02_02_UpsetPlotCompoundShuffled_01_databases_V02.R"
PLOT_SCRIPT="${SCRIPT_DIR}/02_03_UpsetPlotCompoundShuffled_02_plot_V03.R"
for script in "$COMPILE_SCRIPT" "$DATABASE_SCRIPT" "$PLOT_SCRIPT"; do
  [[ -f "$script" ]] || { echo "ERROR: script not found: $script" >&2; exit 1; }
done
command -v bedtools >/dev/null || { echo 'ERROR: bedtools unavailable' >&2; exit 1; }
command -v Rscript >/dev/null || { echo 'ERROR: Rscript unavailable' >&2; exit 1; }

for start in 1 4 7 10 13 16 19 22 25; do
  printf -v A '%02d' "$start"
  printf -v B '%02d' "$((start+1))"
  printf -v C '%02d' "$((start+2))"
  DATASET="pseudomorphs_${A}_${B}_${C}"
  DATA_DIR="${OUT_ROOT}/${DATASET}"
  PLOT_DIR="${PLOT_ROOT}/${DATASET}"
  mkdir -p "$DATA_DIR" "$PLOT_DIR"
  BASE="vmr_${DATASET}.contrastSharing"

  echo
  echo "=================================================================="
  echo "Processing ${DATASET}"
  echo "=================================================================="

  # Phase 1: Pool the six DMR contrasts into compound VMRs.
  bash "$COMPILE_SCRIPT" "$IN_TSV" "$DATA_DIR" "$DATASET"

  # Phase 2: Derive VMR x six-contrast membership table.
  Rscript "$DATABASE_SCRIPT" "$DATASET" "$DATA_DIR"

  # Phase 3: Classify 16 structural analogues and generate genome partitions.
  Rscript "$PLOT_SCRIPT" "$DATASET" \
    "${DATA_DIR}/${BASE}.binary.tsv" \
    "${PLOT_DIR}/${BASE}"

  echo "Completed ${DATASET}"
done

echo
printf '=== DONE: all nine balanced shuffled datasets processed ===\n'
