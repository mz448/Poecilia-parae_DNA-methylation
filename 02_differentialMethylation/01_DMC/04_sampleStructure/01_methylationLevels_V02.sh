#!/bin/bash
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# DATE:   20260808
# AUTHOR: MZF
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#   Merge symmetric CpG methylation files into a single table containing
#   methylation levels for all CpG positions across all samples.
#
#   A methylation value is reported only when a sample has >= 5 reads at
#   that CpG. Otherwise, DNMTools reports NA.
#
# OUTPUT:
#   sampleStructure/compiledCpGs.methylationLevel.min5reads.tsv
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%

set -euo pipefail

# Add DNMTools to the path ------------------------------------------------------

export LD_LIBRARY_PATH=/programs/htslib-1.16/lib
export PATH=/programs/dnmtools-1.2.2/bin:$PATH


# Output -----------------------------------------------------------------------

OUTDIR="sampleStructure"
mkdir -p "$OUTDIR"

OUTFILE="${OUTDIR}/compiledCpGs.methylationLevel.min5reads.tsv"


# Input symmetric CpG files ----------------------------------------------------

FILES=(
    "Sym.forSym.pparfmem001.CpG_report.txt.meth"
    "Sym.forSym.pparfmem002.CpG_report.txt.meth"
    "Sym.forSym.pparfmem003.CpG_report.txt.meth"

    "Sym.forSym.pparpmem004.CpG_report.txt.meth"
    "Sym.forSym.pparpmem005.CpG_report.txt.meth"
    "Sym.forSym.pparpmem006.CpG_report.txt.meth"

    "Sym.forSym.pparymem007.CpG_report.txt.meth"
    "Sym.forSym.pparymem008.CpG_report.txt.meth"
    "Sym.forSym.pparymem009.CpG_report.txt.meth"

    "Sym.forSym.pparimem010.CpG_report.txt.meth"
    "Sym.forSym.pparimem011.CpG_report.txt.meth"
    "Sym.forSym.pparimem012.CpG_report.txt.meth"
)


# Confirm that all input files exist -------------------------------------------

for FILE in "${FILES[@]}"; do

    [[ -s "$FILE" ]] || {
        echo "ERROR: Input file not found or empty: $FILE" >&2
        exit 1
    }

done


# Merge methylomes -------------------------------------------------------------
#
# -t      tabular output
# -f      output methylation fractions
# -r 5    require >= 5 reads to report a methylation fraction
#
# Sites that do not satisfy the read requirement for a sample are reported
# as NA for that sample.

echo "Merging symmetric CpG methylomes..."

dnmtools merge \
    -t \
    -f \
    -r 5 \
    -o "$OUTFILE" \
    "${FILES[@]}"


echo "Done."
echo "Output: $OUTFILE"