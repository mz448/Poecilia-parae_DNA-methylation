#!/usr/bin/env bash
# DATE: 20261122
# AUTHOR: MZF
# SCRIPT: 02_01_compileCompoundShuffledVMRs_V02.sh
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL: Select the six shuffled contrasts from one balanced pseudo-morph dataset,
#       assign globally consistent DMR IDs, and pool DMRs into compound VMRs.
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# USAGE: bash 06_01_compileCompoundShuffledVMRs_V02.sh dmr_all.tsv output_directory pseudomorphs_01_02_03
# INPUT: dmr_all.tsv with chromosome/start/end in columns 1/2/3 and
#        condition/comparison in columns 13/14 (as in the V01 pipeline).
# OUTPUTS: dmr_${DATASET}.withIDs.tsv, dmr_${DATASET}.positions.bed,
#          vmr_${DATASET}.bed, dmr_all.sorted.withID.tsv.
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
set -euo pipefail

IN_TSV="${1:-}"
OUTDIR="${2:-}"
DATASET="${3:-}"

if [[ -z "$IN_TSV" || -z "$OUTDIR" || -z "$DATASET" ]]; then
  echo "Usage: bash $0 dmr_all.tsv output_directory pseudomorphs_01_02_03" >&2
  exit 1
fi
[[ -f "$IN_TSV" ]] || { echo "ERROR: input file not found: $IN_TSV" >&2; exit 1; }
command -v bedtools >/dev/null 2>&1 || { echo "ERROR: bedtools not found" >&2; exit 1; }

# Require three consecutive group numbers from one of the nine defined datasets.
if [[ ! "$DATASET" =~ ^pseudomorphs_([0-9]{2})_([0-9]{2})_([0-9]{2})$ ]]; then
  echo "ERROR: invalid dataset identifier: $DATASET" >&2
  exit 1
fi
N1=$((10#${BASH_REMATCH[1]}))
N2=$((10#${BASH_REMATCH[2]}))
N3=$((10#${BASH_REMATCH[3]}))
if (( N1 < 1 || N3 > 27 || (N1-1)%3 != 0 || N2 != N1+1 || N3 != N1+2 )); then
  echo "ERROR: dataset must represent one of the nine consecutive triples 01–03 through 25–27" >&2
  exit 1
fi
printf -v A 'sM_%02d' "$N1"
printf -v B 'sM_%02d' "$N2"
printf -v C 'sM_%02d' "$N3"

mkdir -p "$OUTDIR"
SUBSTRATE_TSV="${OUTDIR}/dmr_${DATASET}.withIDs.tsv"
INDEXED_BED="${OUTDIR}/dmr_${DATASET}.positions.bed"
VMR_BED="${OUTDIR}/vmr_${DATASET}.bed"
SORTED_ALL="${OUTDIR}/dmr_all.sorted.withID.tsv"
TMP_SELECTED="$(mktemp "${OUTDIR}/.tmp.${DATASET}.selected.XXXXXXXX")"
TMP_MERGE="$(mktemp "${OUTDIR}/.tmp.${DATASET}.merge.XXXXXXXX")"
TMP_EXPECTED="$(mktemp "${OUTDIR}/.tmp.${DATASET}.expected.XXXXXXXX")"
TMP_OBSERVED="$(mktemp "${OUTDIR}/.tmp.${DATASET}.observed.XXXXXXXX")"
TMP_BED_IDS="$(mktemp "${OUTDIR}/.tmp.${DATASET}.bed_ids.XXXXXXXX")"
TMP_VMR_IDS="$(mktemp "${OUTDIR}/.tmp.${DATASET}.vmr_ids.XXXXXXXX")"
trap 'rm -f "$TMP_SELECTED" "$TMP_MERGE" "$TMP_EXPECTED" "$TMP_OBSERVED" "$TMP_BED_IDS" "$TMP_VMR_IDS"' EXIT

# (A) Sort ALL source DMRs and assign IDs BEFORE selecting any contrasts.
#      This preserves identical global DMR IDs across all nine datasets as
#      long as the same dmr_all.tsv is used for every run.
HEADER="$(head -n 1 "$IN_TSV")"
tail -n +2 "$IN_TSV" \
  | LC_ALL=C sort -t $'\t' -k13,13 -k1,1 -k2,2n -k3,3n -k14,14 \
  | awk -F $'\t' -v OFS=$'\t' '{print $0, sprintf("DMR%07d", NR)}' \
  > "$SORTED_ALL"

# (B) Build the six exact pairs from the dataset's three unique pseudo-morph IDs.
printf '%s\n' \
  "shuffled_sex"$'\t'"f_vs_${A}" \
  "shuffled_sex"$'\t'"f_vs_${B}" \
  "shuffled_sex"$'\t'"f_vs_${C}" \
  "shuffled_morph"$'\t'"${A}_vs_${B}" \
  "shuffled_morph"$'\t'"${A}_vs_${C}" \
  "shuffled_morph"$'\t'"${B}_vs_${C}" \
  | LC_ALL=C sort > "$TMP_EXPECTED"

# Match condition AND comparison, never one column alone.
awk -F $'\t' 'NR==FNR {wanted[$1 FS $2]=1; next} (($13 FS $14) in wanted)' \
  "$TMP_EXPECTED" "$SORTED_ALL" > "$TMP_SELECTED"

# Require all six comparison pairs to have at least one DMR (original V01 rule).
awk -F $'\t' -v OFS=$'\t' '{print $13, $14}' "$TMP_SELECTED" \
  | LC_ALL=C sort -u > "$TMP_OBSERVED"
if ! cmp -s "$TMP_EXPECTED" "$TMP_OBSERVED"; then
  echo "ERROR: missing one or more expected condition/comparison pairs in $DATASET" >&2
  diff -u "$TMP_EXPECTED" "$TMP_OBSERVED" >&2 || true
  exit 1
fi

{ printf '%s\tdmr_id\n' "$HEADER"; cat "$TMP_SELECTED"; } > "$SUBSTRATE_TSV"

# (C) Sort BED coordinates and merge DMRs from all six contrasts together.
awk -F $'\t' -v OFS=$'\t' 'NR > 1 {print $1, $2, $3, $NF}' "$SUBSTRATE_TSV" \
  | LC_ALL=C sort -k1,1 -k2,2n -k3,3n > "$INDEXED_BED"
bedtools merge -i "$INDEXED_BED" -d 0 -c 4 -o collapse > "$TMP_MERGE"
awk -F $'\t' -v OFS=$'\t' '{print $1, $2, $3, sprintf("VMR%07d", NR), $4}' \
  "$TMP_MERGE" > "$VMR_BED"

# (D) Validate counts, uniqueness and preservation of all selected DMR IDs.
N_SELECTED=$(wc -l < "$TMP_SELECTED" | tr -d ' ')
N_BED=$(wc -l < "$INDEXED_BED" | tr -d ' ')
N_VMR=$(wc -l < "$VMR_BED" | tr -d ' ')
N_COLLAPSED=$(awk -F $'\t' '{n += split($5, ids, ",")} END {print n+0}' "$VMR_BED")
N_DUPLICATES=$(cut -f4 "$INDEXED_BED" | LC_ALL=C sort | uniq -d | wc -l | tr -d ' ')

printf '=== Compound shuffled VMR compilation QC ===\nDataset: %s\n' "$DATASET"
printf 'Selected DMRs: %s | Indexed BED DMRs: %s | VMRs: %s\n' "$N_SELECTED" "$N_BED" "$N_VMR"
printf 'Collapsed DMR IDs: %s | Duplicate DMR IDs: %s\n' "$N_COLLAPSED" "$N_DUPLICATES"
printf '\nSelected condition/comparison counts:\n'
awk -F $'\t' -v OFS=$'\t' '{count[$13 FS $14]++} END {for (pair in count) print pair, count[pair]}' "$TMP_SELECTED" | LC_ALL=C sort
[[ "$N_SELECTED" -gt 0 && "$N_SELECTED" -eq "$N_BED" && "$N_SELECTED" -eq "$N_COLLAPSED" && "$N_DUPLICATES" -eq 0 ]] || {
  echo 'ERROR: DMR count/ID uniqueness QC failed' >&2
  exit 1
}
cut -f4 "$INDEXED_BED" | LC_ALL=C sort > "$TMP_BED_IDS"
awk -F $'\t' '{n=split($5,ids,","); for(i=1;i<=n;i++) print ids[i]}' "$VMR_BED" | LC_ALL=C sort > "$TMP_VMR_IDS"
if ! cmp -s "$TMP_BED_IDS" "$TMP_VMR_IDS"; then
  echo 'ERROR: contributing DMR IDs in VMR BED differ from the substrate' >&2
  exit 1
fi
printf '\nOutputs:\n  %s\n  %s\n  %s\n  %s\n' "$SUBSTRATE_TSV" "$INDEXED_BED" "$VMR_BED" "$SORTED_ALL"
printf '=== DONE ===\n'
