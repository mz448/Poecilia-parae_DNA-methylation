#!/usr/bin/env bash
# DATE:     20261121
# AUTHOR:   MZF
# SCRIPT:   01_compileDatasetVMRs_V01.sh
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL: 
#         Compile overlapping DMRs from a dataset listed in dmr_sets.tsv.
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# Usage: bash 01_compileDatasetVMRs_V01.sh dmr_all.tsv dmr_sets.tsv dataset output_dir
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
set -euo pipefail
[[ $# -eq 4 ]] || { echo 'Usage: $0 dmr_all.tsv dmr_sets.tsv dataset output_dir' >&2; exit 1; }
DMR="$1"; MAP="$2"; DATASET="$3"; OUT="$4"
[[ -s "$DMR" && -s "$MAP" ]] || { echo 'Missing input files' >&2; exit 1; }
command -v bedtools >/dev/null || { echo 'bedtools not found' >&2; exit 1; }
mkdir -p "$OUT"
SUB="$OUT/dmr_${DATASET}.withIDs.tsv"; BED="$OUT/vmr_${DATASET}.bed"
TMP=$(mktemp -d "$OUT/.compile.XXXXXXXX"); trap 'rm -rf "$TMP"' EXIT

# Strictly select exact condition + comparison combinations from the mapping table.
awk -F '\t' -v ds="$DATASET" 'BEGIN{OFS="\t"} NR==1{next} $3==ds {print $1,$2}' "$MAP" | LC_ALL=C sort -u > "$TMP/pairs"
N=$(wc -l < "$TMP/pairs"); [[ "$N" -eq 6 ]] || { echo "Expected 6 contrast pairs for $DATASET, found $N" >&2; exit 1; }

# IDs are assigned deterministically to the entire DMR table before selection.
head -n 1 "$DMR" > "$TMP/header"
tail -n +2 "$DMR" | LC_ALL=C sort -t $'\t' -k13,13 -k1,1 -k2,2n -k3,3n -k14,14 | awk -F '\t' -v OFS='\t' '{print $0,sprintf("DMR%07d",NR)}' > "$TMP/global"
awk -F '\t' -v OFS='\t' 'NR==FNR {pairs[$1 FS $2]=1;next} (($13 FS $14) in pairs)' "$TMP/pairs" "$TMP/global" > "$TMP/selected"
awk -F '\t' -v OFS='\t' '{print $13,$14}' "$TMP/selected" | LC_ALL=C sort -u > "$TMP/observed"
if ! cmp -s "$TMP/pairs" "$TMP/observed"; then
  echo "DMR table missing contrasts for $DATASET" >&2
  diff -u "$TMP/pairs" "$TMP/observed" >&2 || true
  exit 1
fi
{ printf '%s\tdmr_id\n' "$(cat "$TMP/header")"; cat "$TMP/selected"; } > "$SUB"
awk -F '\t' -v OFS='\t' '{print $1,$2,$3,$NF}' "$TMP/selected" | LC_ALL=C sort -k1,1 -k2,2n -k3,3n > "$TMP/positions"
bedtools merge -i "$TMP/positions" -d 0 -c 4 -o collapse | awk -F '\t' -v OFS='\t' '{print $1,$2,$3,sprintf("VMR%07d",NR),$4}' > "$BED"
[[ -s "$BED" ]] || { echo "No VMRs for $DATASET" >&2; exit 1; }
EXPECTED=$(wc -l < "$TMP/selected"); ACTUAL=$(awk -F '\t' '{n+=split($5,x,",")} END{print n+0}' "$BED")
[[ "$EXPECTED" -eq "$ACTUAL" ]] || { echo 'Merged DMR ID total mismatch' >&2; exit 1; }
echo "Dataset=$DATASET | DMRs=$EXPECTED | VMRs=$(wc -l < "$BED")"
echo "Output: $BED"
