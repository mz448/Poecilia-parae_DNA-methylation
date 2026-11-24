#!/usr/bin/env Rscript
# DATE: 20261122
# AUTHOR: MZF
# SCRIPT: 03_CompareRealVsShuffledVMRs_V02.R
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#   Compare real-data VMR category counts and percentages against the
#   descriptive reference distribution from nine balanced shuffled datasets.
#   For every chromosome partition and category, calculate:
#     Standardized_difference = (Real - Shuffled_mean) / Shuffled_SD
#     Real_to_shuffled_ratio = Real / Shuffled_mean
#   Also compute mean +/- 1 SD and mean +/- 2 SD reference bands for
#   counts and percentages. These are descriptive dispersion bands,
#   NOT confidence intervals, prediction intervals or inferential tests.
#
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# INPUTS (default paths relative to current working directory):
#   plots/pseudomorphs/shuffledVMR_background.globalSummary.tsv
#   plots/complexupset/vmr_real.contrastSharing.biologicalCategories.summary.tsv
#
# USAGE:
#   Rscript 04_CompareRealVsShuffledVMRs_V02.R
#   Rscript 04_CompareRealVsShuffledVMRs_V02.R shuffled_summary.tsv real_summary.tsv [output.tsv]
#
# OUTPUT:
#   plots/pseudomorphs/real_vs_shuffledVMR_background.tsv (by default)
#
# DEPENDENCY: data.table
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
suppressPackageStartupMessages(library(data.table))

# 1. Input and output paths ####
args <- commandArgs(trailingOnly = TRUE)
if (!(length(args) %in% c(0L, 2L, 3L))) {
  stop("Usage: Rscript 04_CompareRealVsShuffledVMRs_V02.R [shuffled_summary.tsv real_summary.tsv [output.tsv]]")
}

shuffled_file <- if (length(args) >= 2L) args[1] else
  "../plots/pseudomorphs/shuffledVMR_background.globalSummary.tsv"
real_file <- if (length(args) >= 2L) args[2] else
  "../plots/complexupset/vmr_real.contrastSharing.biologicalCategories.summary.tsv"
output_file <- if (length(args) == 3L) args[3] else
  "../plots/real_vs_shuffledVMR_background.tsv"

for (path in c(shuffled_file, real_file)) {
  if (!file.exists(path)) stop("Input file not found: ", path)
}

# 2. Read and validate input tables ####
shuffled <- fread(shuffled_file)
real <- fread(real_file)

keys <- c("partition", "biological_category")
shuffled_required <- c(keys, "category_order", "n_datasets", "Mean_N", "SD_N",
                       "Mean_percentage", "SD_percentage")
real_required <- c(keys, "category_order", "N", "percentage", "total_vmrs")

for (nm in setdiff(shuffled_required, names(shuffled))) {
  stop("Missing column in shuffled summary: ", nm)
}
for (nm in setdiff(real_required, names(real))) {
  stop("Missing column in real summary: ", nm)
}

if (anyDuplicated(shuffled, by = keys) || anyDuplicated(real, by = keys)) {
  stop("Duplicate partition/category pairs detected in input files")
}
if (anyNA(shuffled[, ..shuffled_required]) || anyNA(real[, ..real_required])) {
  stop("Required input columns contain missing values")
}
if (!setequal(
  paste(shuffled$partition, shuffled$biological_category, sep = "||"),
  paste(real$partition, real$biological_category, sep = "||")
)) {
  stop("Real and shuffled files do not contain identical partition/category combinations")
}

# 3. Join real values with shuffled reference statistics ####
# Keep the real category-order column and explicitly name all reported metrics.
real_subset <- real[, .(
  partition, biological_category, category_order,
  Real_N = N,
  Real_percentage = percentage,
  Real_total_vmrs = total_vmrs
)]

shuffled_subset <- shuffled[, .(
  partition, biological_category,
  Shuffled_category_order = category_order,
  n_datasets, Mean_N, SD_N, Mean_percentage, SD_percentage
)]

comparison <- merge(real_subset, shuffled_subset, by = keys, sort = FALSE)
if (any(comparison$category_order != comparison$Shuffled_category_order)) {
  stop("Real and shuffled category order do not match")
}
comparison[, Shuffled_category_order := NULL]

# 4. Compute descriptive standardized differences and ratios ####
# A zero SD means standardized difference is undefined (NA).
# A zero shuffled mean makes the real/shuffled ratio undefined (NA).
# Percentage-based metrics are included because total VMR counts can vary.
comparison[, `:=`(
  Standardized_difference_N = fifelse(
    SD_N > 0, (Real_N - Mean_N) / SD_N, NA_real_
  ),
  Real_to_shuffled_ratio_N = fifelse(
    Mean_N > 0, Real_N / Mean_N, NA_real_
  ),
  Standardized_difference_percentage = fifelse(
    SD_percentage > 0,
    (Real_percentage - Mean_percentage) / SD_percentage,
    NA_real_
  ),
  Real_to_shuffled_ratio_percentage = fifelse(
    Mean_percentage > 0,
    Real_percentage / Mean_percentage,
    NA_real_
  )
)]

# 5. Calculate descriptive shuffled reference bands ####
#
# These bounds are intended for horizontal line/band overlays showing the
# variation among the nine balanced shuffled datasets.
#
# The mean is already stored in Mean_N / Mean_percentage.
# Mean +/- SD is the primary descriptive band; +/- 2 SD is optional.
# Do NOT label these bands as 68% or 95% confidence intervals.
# The SD summarizes variation among shuffled arrangements, not
# uncertainty around the mean, and the distribution need not be normal.
# Counts cannot be negative; percentages are constrained to [0, 100].
comparison[, `:=`(
  Shuffled_lower_1SD_N = pmax(0, Mean_N - SD_N),
  Shuffled_upper_1SD_N = Mean_N + SD_N,
  # Shuffled_lower_2SD_N = pmax(0, Mean_N - 2 * SD_N),
  # Shuffled_upper_2SD_N = Mean_N + 2 * SD_N,
  Shuffled_lower_1SD_percentage = pmax(0, Mean_percentage - SD_percentage),
  Shuffled_upper_1SD_percentage = pmin(100, Mean_percentage + SD_percentage)
  # Shuffled_lower_2SD_percentage = pmax(0, Mean_percentage - 2 * SD_percentage),
  # Shuffled_upper_2SD_percentage = pmin(100, Mean_percentage + 2 * SD_percentage)
)]

# 6. Validate, order and export ####
if (any(comparison$n_datasets != 9L)) {
  warning("Not every shuffled reference is based on exactly nine datasets")
}
if (any(comparison$Real_N < 0 | comparison$Mean_N < 0 |
        comparison$SD_N < 0 | comparison$SD_percentage < 0)) {
  stop("Invalid negative count or SD encountered")
}

partition_order <- c("Whole_genome", "Autosomes", "Sex_chromosome")
comparison[, partition_rank := match(partition, partition_order)]
setorder(comparison, partition_rank, category_order)
comparison[, partition_rank := NULL]
setcolorder(comparison, c(
  "partition", "category_order", "biological_category", "n_datasets",
  "Real_N", "Mean_N", "SD_N", "Standardized_difference_N",
  "Real_to_shuffled_ratio_N",
  "Shuffled_lower_1SD_N", "Shuffled_upper_1SD_N",
  # "Shuffled_lower_2SD_N", "Shuffled_upper_2SD_N",
  "Real_percentage", "Mean_percentage", "SD_percentage",
  "Shuffled_lower_1SD_percentage", "Shuffled_upper_1SD_percentage",
  # "Shuffled_lower_2SD_percentage", "Shuffled_upper_2SD_percentage",
  "Standardized_difference_percentage",
  "Real_to_shuffled_ratio_percentage", "Real_total_vmrs"
))

dir.create(dirname(output_file), showWarnings = FALSE, recursive = TRUE)
fwrite(comparison, output_file, sep = "\t", quote = FALSE, na = "NA")

cat("=== Real vs shuffled VMR background ===\n")
cat("Category/partition rows: ", nrow(comparison), "\n", sep = "")
print(comparison[, .(partition, biological_category,
                     Real_N, Mean_N, SD_N,
                     Shuffled_lower_1SD_N, Shuffled_upper_1SD_N,
                     Standardized_difference_N, Real_to_shuffled_ratio_N)])
cat("\nSaved: ", output_file, "\n", sep = "")
