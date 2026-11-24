#!/usr/bin/env bash

# DATE:     20261121
# AUTHOR:   MZF
# SCRIPT:   02_calculateMethylation_V09.sh
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#           Map 12 raw Sym.forSym methylation profiles onto dataset-specific VMRs.
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# Usage: bash 02_calculateMethylation_V09.sh dataset vmr.bed raw_cpg_dir output_dir script_dir
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
set -euo pipefail
[[ $# -eq 5 ]] || { echo 'Usage: $0 dataset vmr.bed raw_cpg_dir output_dir script_dir' >&2; exit 1; }
DATASET="$1"; VMR="$2"; CPGDIR="$3"; OUT="$4"; SCRIPTS="$5"
[[ -s "$VMR" ]] || { echo "Missing VMR BED $VMR" >&2; exit 1; }
command -v bedtools >/dev/null || { echo 'bedtools not found' >&2; exit 1; }
mkdir -p "$OUT/mapped" "$OUT/formatted"
LC_ALL=C sort -k1,1 -k2,2n "$VMR" > "$OUT/vmr.${DATASET}.sorted.bed"
VMR_SORTED="$OUT/vmr.${DATASET}.sorted.bed"
VMR_N=$(wc -l < "$VMR_SORTED")
shopt -s nullglob
FILES=("$CPGDIR"/Sym.forSym.ppar*mem*.CpG_report.txt.meth)
[[ ${#FILES[@]} -eq 12 ]] || { echo "Expected exactly 12 CpG inputs, found ${#FILES[@]} in $CPGDIR" >&2; exit 1; }
for INPUT in "${FILES[@]}"; do
  BASE=$(basename "$INPUT" .CpG_report.txt.meth)
  SID=${BASE#Sym.forSym.}
  [[ "$SID" =~ ^ppar([fipy])mem[0-9]{3}$ ]] || { echo "Unexpected sample $SID" >&2; exit 1; }
  FORM="$OUT/formatted/${SID}.CpG.bed"
  MAP="$OUT/mapped/${SID}.vmr_meanMeth_meanCov.tsv"
  # Symmetric CpG format: chrom, 1-based position, strand, context, methylation FRACTION, coverage.
  # Convert to BED intervals [pos-1, pos) and 0-100% methylation. Exclude low-coverage sites.
  awk -F '\t' -v OFS='\t' '($1 ~ /^Parae_(0[1-9]|1[0-9]|2[0-3])$/) && $4=="CpG" && ($6+0)>=1 && $2>=1 && $5!="NA" {print $1,$2-1,$2,100*$5,$6}' "$INPUT" | LC_ALL=C sort -k1,1 -k2,2n > "$FORM"
  bedtools map -a "$VMR_SORTED" -b "$FORM" -c 4,5 -o mean,mean -null NA -sorted > "$MAP"
  [[ $(wc -l < "$MAP") -eq "$VMR_N" ]] || { echo "Mapping row count mismatch for $SID" >&2; exit 1; }
  echo "Mapped $SID"
done
Rscript "$SCRIPTS/02_assembleMethylation_V01.R" "$DATASET" "$OUT"
