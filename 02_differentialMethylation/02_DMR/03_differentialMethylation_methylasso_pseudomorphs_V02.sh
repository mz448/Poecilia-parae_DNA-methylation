#!/bin/bash
#SBATCH --job-name=methylasso_Pseudomorphs.sh
#SBATCH --mail-user=mz448@cornell.edu
#SBATCH --mail-type=ALL
#SBATCH --ntasks=2
#SBATCH --mem=500G
#SBATCH --partition=regular
#SBATCH --qos=regular
#SBATCH -o ./logs/%x_%j.out
#SBATCH -e ./logs/%x_%j.err

# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL: To perform differential methylation detection using Methylasso 
#  Using emseq samples that have been processed to become symetrical at 
# CpG sites (from BISMARk alignment and then DNMTools SYM func.)
#  The detection is done in contrasts keeping the shuffled phenotypes (pseudomorphs)
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%

# Set variables
SIF="/programs/methylasso-1/methylasso.sif"
SCRIPT="/MethyLasso.R"
OUTBASE="/local/storage/Projects/ppar_emseq/analysis/011_emseq_pparae_muscle/02_differentialMethylation/02_DMR/data/01_methylasso/methylasso_DMRs_pseudomophs"

# FUNCTION: run_methylasso ()
#  Runs differential methylation analysis for two groups and also outputs individual profiles
#  Takes: group_name 1, comma-separated sample list 1, 
# group_name 2, comma-separated sample list 2, output subfolder
run_methylasso () {
  group_name1="$1"
  samples1="$2"
  group_name2="$3"
  samples2="$4"
  outdir="$5"
  mkdir -p "$outdir"
  /usr/bin/time -v singularity exec --bind $PWD --pwd $PWD "$SIF" \
  Rscript "$SCRIPT" \
  --n1 "$group_name1" --c1 "$samples1" \
  --n2 "$group_name2" --c2 "$samples2" \
  --cov 5 \
  --meth 4 \
  -c 5 \
  -d 0.1 \
  -p 0.0001 \
  --max_distance 500 \
  --min_width 100 \
  -o "$outdir" \
  2>> "$outdir/memory_usage.log" &
}

# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# - All 9 males are represented in each set.
# - No pseudo-morph composition is repeated between sets.
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%

# Shuffled set (1)
run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
  sM_01 "methylasso.imem010.txt,methylasso.pmem005.txt,methylasso.ymem009.txt" \
  $OUTBASE/shuffled_sex/f_vs_sM_01
wait

run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
  sM_02 "methylasso.imem011.txt,methylasso.pmem006.txt,methylasso.ymem007.txt" \
  $OUTBASE/shuffled_sex/f_vs_sM_02
wait

run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
  sM_03 "methylasso.imem012.txt,methylasso.pmem004.txt,methylasso.ymem008.txt" \
  $OUTBASE/shuffled_sex/f_vs_sM_03
wait

run_methylasso sM_01 "methylasso.imem010.txt,methylasso.pmem005.txt,methylasso.ymem009.txt" \
  sM_02 "methylasso.imem011.txt,methylasso.pmem006.txt,methylasso.ymem007.txt" \
  $OUTBASE/shuffled_morph/sM_01_vs_sM_02
wait

run_methylasso sM_01 "methylasso.imem010.txt,methylasso.pmem005.txt,methylasso.ymem009.txt" \
  sM_03 "methylasso.imem012.txt,methylasso.pmem004.txt,methylasso.ymem008.txt" \
  $OUTBASE/shuffled_morph/sM_01_vs_sM_03
wait

run_methylasso sM_02 "methylasso.imem011.txt,methylasso.pmem006.txt,methylasso.ymem007.txt" \
  sM_03 "methylasso.imem012.txt,methylasso.pmem004.txt,methylasso.ymem008.txt" \
  $OUTBASE/shuffled_morph/sM_02_vs_sM_03
wait

# Shuffled set (2)
run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
  sM_04 "methylasso.imem010.txt,methylasso.pmem005.txt,methylasso.ymem007.txt" \
  $OUTBASE/shuffled_sex/f_vs_sM_04 
wait

run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
  sM_05 "methylasso.imem011.txt,methylasso.pmem006.txt,methylasso.ymem008.txt" \
  $OUTBASE/shuffled_sex/f_vs_sM_05
wait

run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
  sM_06 "methylasso.imem012.txt,methylasso.pmem004.txt,methylasso.ymem009.txt" \
  $OUTBASE/shuffled_sex/f_vs_sM_06
wait

run_methylasso sM_04 "methylasso.imem010.txt,methylasso.pmem005.txt,methylasso.ymem007.txt" \
  sM_05 "methylasso.imem011.txt,methylasso.pmem006.txt,methylasso.ymem008.txt" \
  $OUTBASE/shuffled_morph/sM_04_vs_sM_05
wait

run_methylasso sM_04 "methylasso.imem010.txt,methylasso.pmem005.txt,methylasso.ymem007.txt" \
  sM_06 "methylasso.imem012.txt,methylasso.pmem004.txt,methylasso.ymem009.txt" \
  $OUTBASE/shuffled_morph/sM_04_vs_sM_06
wait

run_methylasso sM_05 "methylasso.imem011.txt,methylasso.pmem006.txt,methylasso.ymem008.txt" \
  sM_06 "methylasso.imem012.txt,methylasso.pmem004.txt,methylasso.ymem009.txt" \
  $OUTBASE/shuffled_morph/sM_05_vs_sM_06
wait


# Shuffled set (3)
run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
  sM_07 "methylasso.imem010.txt,methylasso.pmem005.txt,methylasso.ymem008.txt" \
  $OUTBASE/shuffled_sex/f_vs_sM_07
wait

run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
  sM_08 "methylasso.imem011.txt,methylasso.pmem006.txt,methylasso.ymem009.txt" \
  $OUTBASE/shuffled_sex/f_vs_sM_08
wait

run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
  sM_09 "methylasso.imem012.txt,methylasso.pmem004.txt,methylasso.ymem007.txt" \
  $OUTBASE/shuffled_sex/f_vs_sM_09
wait

run_methylasso sM_07 "methylasso.imem010.txt,methylasso.pmem005.txt,methylasso.ymem008.txt" \
  sM_08 "methylasso.imem011.txt,methylasso.pmem006.txt,methylasso.ymem009.txt" \
  $OUTBASE/shuffled_morph/sM_07_vs_sM_08
wait

run_methylasso sM_07 "methylasso.imem010.txt,methylasso.pmem005.txt,methylasso.ymem008.txt" \
  sM_09 "methylasso.imem012.txt,methylasso.pmem004.txt,methylasso.ymem007.txt" \
  $OUTBASE/shuffled_morph/sM_07_vs_sM_09
wait

run_methylasso sM_08 "methylasso.imem011.txt,methylasso.pmem006.txt,methylasso.ymem009.txt" \
  sM_09 "methylasso.imem012.txt,methylasso.pmem004.txt,methylasso.ymem007.txt" \
  $OUTBASE/shuffled_morph/sM_08_vs_sM_09
wait


# Shuffled set (4)
run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
  sM_10 "methylasso.imem010.txt,methylasso.pmem006.txt,methylasso.ymem007.txt" \
  $OUTBASE/shuffled_sex/f_vs_sM_10
wait

run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
  sM_11 "methylasso.imem011.txt,methylasso.pmem004.txt,methylasso.ymem008.txt" \
  $OUTBASE/shuffled_sex/f_vs_sM_11
wait

run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
  sM_12 "methylasso.imem012.txt,methylasso.pmem005.txt,methylasso.ymem009.txt" \
  $OUTBASE/shuffled_sex/f_vs_sM_12
wait

run_methylasso sM_10 "methylasso.imem010.txt,methylasso.pmem006.txt,methylasso.ymem007.txt" \
  sM_11 "methylasso.imem011.txt,methylasso.pmem004.txt,methylasso.ymem008.txt" \
  $OUTBASE/shuffled_morph/sM_10_vs_sM_11
wait

run_methylasso sM_10 "methylasso.imem010.txt,methylasso.pmem006.txt,methylasso.ymem007.txt" \
  sM_12 "methylasso.imem012.txt,methylasso.pmem005.txt,methylasso.ymem009.txt" \
  $OUTBASE/shuffled_morph/sM_10_vs_sM_12
wait

run_methylasso sM_11 "methylasso.imem011.txt,methylasso.pmem004.txt,methylasso.ymem008.txt" \
  sM_12 "methylasso.imem012.txt,methylasso.pmem005.txt,methylasso.ymem009.txt" \
  $OUTBASE/shuffled_morph/sM_11_vs_sM_12
wait


# Shuffled set (5)
run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
  sM_13 "methylasso.imem010.txt,methylasso.pmem006.txt,methylasso.ymem008.txt" \
  $OUTBASE/shuffled_sex/f_vs_sM_13
wait

run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
sM_14 "methylasso.imem011.txt,methylasso.pmem004.txt,methylasso.ymem009.txt" \
$OUTBASE/shuffled_sex/f_vs_sM_14
wait

run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
sM_15 "methylasso.imem012.txt,methylasso.pmem005.txt,methylasso.ymem007.txt" \
$OUTBASE/shuffled_sex/f_vs_sM_15
wait

run_methylasso sM_13 "methylasso.imem010.txt,methylasso.pmem006.txt,methylasso.ymem008.txt" \
sM_14 "methylasso.imem011.txt,methylasso.pmem004.txt,methylasso.ymem009.txt" \
$OUTBASE/shuffled_morph/sM_13_vs_sM_14
wait

run_methylasso sM_13 "methylasso.imem010.txt,methylasso.pmem006.txt,methylasso.ymem008.txt" \
sM_15 "methylasso.imem012.txt,methylasso.pmem005.txt,methylasso.ymem007.txt" \
$OUTBASE/shuffled_morph/sM_13_vs_sM_15
wait

run_methylasso sM_14 "methylasso.imem011.txt,methylasso.pmem004.txt,methylasso.ymem009.txt" \
sM_15 "methylasso.imem012.txt,methylasso.pmem005.txt,methylasso.ymem007.txt" \
$OUTBASE/shuffled_morph/sM_14_vs_sM_15
wait


# Shuffled set (6)
run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
sM_16 "methylasso.imem010.txt,methylasso.pmem006.txt,methylasso.ymem009.txt" \
$OUTBASE/shuffled_sex/f_vs_sM_16
wait

run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
sM_17 "methylasso.imem011.txt,methylasso.pmem004.txt,methylasso.ymem007.txt" \
$OUTBASE/shuffled_sex/f_vs_sM_17
wait

run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
sM_18 "methylasso.imem012.txt,methylasso.pmem005.txt,methylasso.ymem008.txt" \
$OUTBASE/shuffled_sex/f_vs_sM_18
wait

run_methylasso sM_16 "methylasso.imem010.txt,methylasso.pmem006.txt,methylasso.ymem009.txt" \
sM_17 "methylasso.imem011.txt,methylasso.pmem004.txt,methylasso.ymem007.txt" \
$OUTBASE/shuffled_morph/sM_16_vs_sM_17
wait

run_methylasso sM_16 "methylasso.imem010.txt,methylasso.pmem006.txt,methylasso.ymem009.txt" \
sM_18 "methylasso.imem012.txt,methylasso.pmem005.txt,methylasso.ymem008.txt" \
$OUTBASE/shuffled_morph/sM_16_vs_sM_18
wait

run_methylasso sM_17 "methylasso.imem011.txt,methylasso.pmem004.txt,methylasso.ymem007.txt" \
sM_18 "methylasso.imem012.txt,methylasso.pmem005.txt,methylasso.ymem008.txt" \
$OUTBASE/shuffled_morph/sM_17_vs_sM_18
wait


# Shuffled set (7)
run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
sM_19 "methylasso.imem010.txt,methylasso.pmem004.txt,methylasso.ymem008.txt" \
$OUTBASE/shuffled_sex/f_vs_sM_19
wait

run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
sM_20 "methylasso.imem011.txt,methylasso.pmem005.txt,methylasso.ymem009.txt" \
$OUTBASE/shuffled_sex/f_vs_sM_20
wait

run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
sM_21 "methylasso.imem012.txt,methylasso.pmem006.txt,methylasso.ymem007.txt" \
$OUTBASE/shuffled_sex/f_vs_sM_21
wait

run_methylasso sM_19 "methylasso.imem010.txt,methylasso.pmem004.txt,methylasso.ymem008.txt" \
sM_20 "methylasso.imem011.txt,methylasso.pmem005.txt,methylasso.ymem009.txt" \
$OUTBASE/shuffled_morph/sM_19_vs_sM_20
wait

run_methylasso sM_19 "methylasso.imem010.txt,methylasso.pmem004.txt,methylasso.ymem008.txt" \
sM_21 "methylasso.imem012.txt,methylasso.pmem006.txt,methylasso.ymem007.txt" \
$OUTBASE/shuffled_morph/sM_19_vs_sM_21
wait

run_methylasso sM_20 "methylasso.imem011.txt,methylasso.pmem005.txt,methylasso.ymem009.txt" \
sM_21 "methylasso.imem012.txt,methylasso.pmem006.txt,methylasso.ymem007.txt" \
$OUTBASE/shuffled_morph/sM_20_vs_sM_21
wait


# Shuffled set (8)
run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
sM_22 "methylasso.imem010.txt,methylasso.pmem004.txt,methylasso.ymem009.txt" \
$OUTBASE/shuffled_sex/f_vs_sM_22
wait

run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
sM_23 "methylasso.imem011.txt,methylasso.pmem005.txt,methylasso.ymem007.txt" \
$OUTBASE/shuffled_sex/f_vs_sM_23
wait

run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
sM_24 "methylasso.imem012.txt,methylasso.pmem006.txt,methylasso.ymem008.txt" \
$OUTBASE/shuffled_sex/f_vs_sM_24
wait

run_methylasso sM_22 "methylasso.imem010.txt,methylasso.pmem004.txt,methylasso.ymem009.txt" \
sM_23 "methylasso.imem011.txt,methylasso.pmem005.txt,methylasso.ymem007.txt" \
$OUTBASE/shuffled_morph/sM_22_vs_sM_23
wait

run_methylasso sM_22 "methylasso.imem010.txt,methylasso.pmem004.txt,methylasso.ymem009.txt" \
sM_24 "methylasso.imem012.txt,methylasso.pmem006.txt,methylasso.ymem008.txt" \
$OUTBASE/shuffled_morph/sM_22_vs_sM_24
wait

run_methylasso sM_23 "methylasso.imem011.txt,methylasso.pmem005.txt,methylasso.ymem007.txt" \
sM_24 "methylasso.imem012.txt,methylasso.pmem006.txt,methylasso.ymem008.txt" \
$OUTBASE/shuffled_morph/sM_23_vs_sM_24
wait


# Shuffled set (9)
run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
sM_25 "methylasso.imem010.txt,methylasso.pmem004.txt,methylasso.ymem007.txt" \
$OUTBASE/shuffled_sex/f_vs_sM_25
wait

run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
sM_26 "methylasso.imem011.txt,methylasso.pmem005.txt,methylasso.ymem008.txt" \
$OUTBASE/shuffled_sex/f_vs_sM_26
wait

run_methylasso f "methylasso.fmem001.txt,methylasso.fmem002.txt,methylasso.fmem003.txt" \
sM_27 "methylasso.imem012.txt,methylasso.pmem006.txt,methylasso.ymem009.txt" \
$OUTBASE/shuffled_sex/f_vs_sM_27
wait

run_methylasso sM_25 "methylasso.imem010.txt,methylasso.pmem004.txt,methylasso.ymem007.txt" \
sM_26 "methylasso.imem011.txt,methylasso.pmem005.txt,methylasso.ymem008.txt" \
$OUTBASE/shuffled_morph/sM_25_vs_sM_26
wait

run_methylasso sM_25 "methylasso.imem010.txt,methylasso.pmem004.txt,methylasso.ymem007.txt" \
sM_27 "methylasso.imem012.txt,methylasso.pmem006.txt,methylasso.ymem009.txt" \
$OUTBASE/shuffled_morph/sM_25_vs_sM_27
wait

run_methylasso sM_26 "methylasso.imem011.txt,methylasso.pmem005.txt,methylasso.ymem008.txt" \
sM_27 "methylasso.imem012.txt,methylasso.pmem006.txt,methylasso.ymem009.txt" \
$OUTBASE/shuffled_morph/sM_26_vs_sM_27
wait