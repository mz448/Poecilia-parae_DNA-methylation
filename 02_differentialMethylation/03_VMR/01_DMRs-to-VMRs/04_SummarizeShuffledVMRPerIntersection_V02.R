#!/usr/bin/env Rscript
# DATE: 20261125
# AUTHOR: MZF
# SCRIPT: 04_SummarizeShuffledVMRPerIntersection_V02.R
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#   Estimate the balanced-shuffled background number of VMRs PER UpSet bar
#   within each of the six contrast-sharing categories.
#
#   For each of 9 balanced pseudo-morph datasets and each genomic partition:
#     (1) Divide the exclusive category VMR total by the number of patterns
#         belonging to that category (1, 3, 3, 3, 6, or 47).
#     (2) Compute the mean and SD of those nine dataset-level averages.
#     (3) Report mean +/- 1 SD as a DESCRIPTIVE reference band for plotting.
#
#   -> CATEGORY-WIDE averages across UpSet bars.
#
#   Six contrasts generate 2^6 - 1 = 63 possible nonempty intersections.
#   The five selected biological categories account for 16 intersections.
#   The remaining 47 intersections belong to "Other contrast combinations".
#
#   All possible intersections are included in the denominator, including
#   those with zero observed VMRs.
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# INPUT:
#   plot_root/pseudomorphs_##_##_##/
#     vmr_pseudomorphs_##_##_##.contrastSharing.biologicalCategories.summary.tsv
#
# USAGE:
#   Rscript 04_SummarizeShuffledVMRPerIntersection_V02.R plot_root [output_dir]
#
# OUTPUTS (output_dir, by default plot_root):
#   shuffledVMR_background.perIntersection.allDatasets.tsv   (162 rows)
#   shuffledVMR_background.perIntersection.globalSummary.tsv (18 rows)
#
# DEPENDENCY: data.table
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%

suppressPackageStartupMessages(library(data.table))

# 1. Command-line arguments and metadata ####

args <- commandArgs(trailingOnly = TRUE)

if (!(length(args) %in% 1:2)) {
  stop(
    "Usage: Rscript 04_SummarizeShuffledVMRPerIntersection_V02.R ",
    "plot_root [output_dir]"
  )
}

plot_root <- args[1]
output_dir <- if (length(args) == 2L) args[2] else plot_root

if (!dir.exists(plot_root)) {
  stop("Plot root does not exist: ", plot_root)
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

starts <- seq.int(1L, 25L, by = 3L)

datasets <- sprintf(
  "pseudomorphs_%02d_%02d_%02d",
  starts,
  starts + 1L,
  starts + 2L
)

partitions <- c(
  "Whole_genome",
  "Autosomes",
  "Sex_chromosome"
)

# Fixed numbers of EXACT, mutually exclusive UpSet intersections per category.
# Six contrasts generate 63 nonempty intersections.
# The five selected biological categories account for 16 intersections.
# The remaining 47 belong to "Other contrast combinations".

pattern_counts <- data.table(
  category_order = 1:6,
  biological_category = c(
    "Sex-associated",
    "Sex + morph",
    "Cross-phenotype",
    "Morph-specific",
    "Pairwise-specific",
    "Other contrast combinations"
  ),
  n_patterns = c(1L, 3L, 3L, 3L, 6L, 47L)
)

# Validate the total number of possible intersections.

if (sum(pattern_counts$n_patterns) != (2^6 - 1)) {
  stop("Category pattern counts do not sum to 63 intersections")
}

all_categories <- pattern_counts$biological_category

expected_keys <- CJ(
  partition = partitions,
  biological_category = all_categories,
  sorted = FALSE
)

# Expected numbers of observations in the output tables.

expected_dataset_rows <- length(datasets) *
  length(partitions) *
  length(all_categories)

expected_global_rows <- length(partitions) *
  length(all_categories)


# 2. Load each shuffled category summary with strict validation ####

read_dataset <- function(dataset) {
  
  path <- file.path(
    plot_root,
    dataset,
    paste0(
      "vmr_",
      dataset,
      ".contrastSharing.biologicalCategories.summary.tsv"
    )
  )
  
  if (!file.exists(path)) {
    stop("Missing file for ", dataset, ": ", path)
  }
  
  x <- fread(path)
  
  required <- c(
    "partition",
    "category_order",
    "biological_category",
    "N",
    "percentage",
    "total_vmrs"
  )
  
  missing <- setdiff(required, names(x))
  
  if (length(missing)) {
    stop(
      dataset,
      ": missing columns: ",
      paste(missing, collapse = ", ")
    )
  }
  
  x <- x[, ..required]
  
  # Validate the number and uniqueness of category/partition rows.
  
  if (
    nrow(x) != expected_global_rows ||
    anyNA(x) ||
    anyDuplicated(
      x,
      by = c("partition", "biological_category")
    )
  ) {
    stop(
      dataset,
      ": expected ",
      expected_global_rows,
      " complete, unique category/partition rows"
    )
  }
  
  present <- x[, .(partition, biological_category)]
  
  if (
    nrow(fsetdiff(present, expected_keys)) ||
    nrow(fsetdiff(expected_keys, present))
  ) {
    stop(
      dataset,
      ": missing or unexpected partition/category combinations"
    )
  }
  
  # Validate category order.
  
  if (
    any(
      x$category_order !=
      match(x$biological_category, all_categories)
    )
  ) {
    stop(dataset, ": inconsistent category order")
  }
  
  # Validate counts and percentages.
  
  if (
    !is.numeric(x$N) ||
    !is.numeric(x$total_vmrs) ||
    !is.numeric(x$percentage) ||
    any(x$N < 0 | x$N != floor(x$N)) ||
    any(
      x$total_vmrs < 0 |
      x$total_vmrs != floor(x$total_vmrs)
    ) ||
    any(x$percentage < 0 | x$percentage > 100)
  ) {
    stop(dataset, ": invalid counts or percentages")
  }
  
  # Verify that category counts sum to the total number of VMRs
  # in each genomic partition.
  
  qc <- x[, .(
    sum_N = sum(N),
    min_total = min(total_vmrs),
    max_total = max(total_vmrs)
  ), by = partition]
  
  if (
    any(
      qc$min_total != qc$max_total |
      qc$sum_N != qc$min_total
    )
  ) {
    stop(
      dataset,
      ": category counts do not sum to partition totals"
    )
  }
  
  # Verify that reported percentages agree with category counts.
  
  expected_pct <- ifelse(
    x$total_vmrs > 0,
    100 * x$N / x$total_vmrs,
    0
  )
  
  if (any(abs(x$percentage - expected_pct) > 1e-5)) {
    stop(
      dataset,
      ": category percentages inconsistent with counts"
    )
  }
  
  x[, DATASET := dataset]
  
  x
}

all_categories_data <- rbindlist(
  lapply(datasets, read_dataset),
  use.names = TRUE
)

if (nrow(all_categories_data) != expected_dataset_rows) {
  stop(
    "Expected ",
    expected_dataset_rows,
    " category observations across ",
    length(datasets),
    " datasets"
  )
}


# 3. Convert category totals to mean VMRs per UpSet intersection ####

# For each dataset:
#   Mean over K bars = sum of its exclusive category counts / K.
#
# Zero-count intersections are included implicitly in this average.
#
# All six categories are retained, including
# "Other contrast combinations" (K = 47).

per_dataset <- merge(
  all_categories_data,
  pattern_counts,
  by = c("biological_category", "category_order"),
  all.x = TRUE,
  sort = FALSE
)

if (
  anyNA(per_dataset$n_patterns) ||
  nrow(per_dataset) != expected_dataset_rows
) {
  stop("Unexpected category observations")
}

# Calculate the average count and percentage per intersection.

per_dataset[, `:=`(
  Mean_per_intersection = N / n_patterns,
  Mean_percentage_per_intersection = percentage / n_patterns
)]

setcolorder(
  per_dataset,
  c(
    "DATASET",
    "partition",
    "category_order",
    "biological_category",
    "n_patterns",
    "N",
    "percentage",
    "total_vmrs",
    "Mean_per_intersection",
    "Mean_percentage_per_intersection"
  )
)

per_dataset[, partition_rank := match(partition, partitions)]

setorder(
  per_dataset,
  DATASET,
  partition_rank,
  category_order
)

per_dataset[, partition_rank := NULL]


# 4. Across-dataset descriptive mean, SD, and reference bands ####

# Each complete shuffled dataset contributes ONE observation
# per category and genomic partition.
#
# The mean and SD describe variation among the nine dataset-level
# per-intersection averages.

global <- per_dataset[, .(
  
  n_datasets = .N,
  
  Mean_per_intersection = mean(
    Mean_per_intersection
  ),
  
  SD_per_intersection = sd(
    Mean_per_intersection
  ),
  
  Min_per_intersection = min(
    Mean_per_intersection
  ),
  
  Max_per_intersection = max(
    Mean_per_intersection
  ),
  
  Mean_percentage_per_intersection = mean(
    Mean_percentage_per_intersection
  ),
  
  SD_percentage_per_intersection = sd(
    Mean_percentage_per_intersection
  )
  
), by = .(
  partition,
  category_order,
  biological_category,
  n_patterns
)]

# Validate the number of categories and contributing datasets.

if (
  nrow(global) != expected_global_rows ||
  any(global$n_datasets != length(datasets))
) {
  stop(
    "Expected ",
    expected_global_rows,
    " rows, each summarized across ",
    length(datasets),
    " shuffled datasets"
  )
}

# Calculate descriptive reference bands (mean +/- 1 SD).
# Lower bounds are restricted to zero.
# Percentage upper bounds are restricted to 100.

global[, `:=`(
  
  Lower_1SD = pmax(
    0,
    Mean_per_intersection - SD_per_intersection
  ),
  
  Upper_1SD =
    Mean_per_intersection + SD_per_intersection,
  
  Lower_1SD_percentage = pmax(
    0,
    Mean_percentage_per_intersection -
      SD_percentage_per_intersection
  ),
  
  Upper_1SD_percentage = pmin(
    100,
    Mean_percentage_per_intersection +
      SD_percentage_per_intersection
  )
)]

setcolorder(
  global,
  c(
    "partition",
    "category_order",
    "biological_category",
    "n_patterns",
    "n_datasets",
    "Mean_per_intersection",
    "SD_per_intersection",
    "Lower_1SD",
    "Upper_1SD",
    "Min_per_intersection",
    "Max_per_intersection",
    "Mean_percentage_per_intersection",
    "SD_percentage_per_intersection",
    "Lower_1SD_percentage",
    "Upper_1SD_percentage"
  )
)

global[, partition_rank := match(partition, partitions)]

setorder(
  global,
  partition_rank,
  category_order
)

global[, partition_rank := NULL]


# 5. Export ####

out_all <- file.path(
  output_dir,
  "shuffledVMR_background.perIntersection.allDatasets_V02.tsv"
)

out_global <- file.path(
  output_dir,
  "shuffledVMR_background.perIntersection.globalSummary_V02.tsv"
)

fwrite(
  per_dataset,
  out_all,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

fwrite(
  global,
  out_global,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

# Report results.

cat(
  "=== Balanced shuffled VMR background per UpSet intersection ===\n"
)

cat(
  "Datasets: ", length(datasets),
  " | Genomic partitions: ", length(partitions),
  " | Categories: ", length(all_categories),
  " | Total possible intersections: ", sum(pattern_counts$n_patterns),
  "\n",
  sep = ""
)

cat(
  "Per-dataset rows: ", nrow(per_dataset),
  " | Global rows: ", nrow(global),
  "\n",
  sep = ""
)

print(
  global[, .(
    partition,
    biological_category,
    n_patterns,
    n_datasets,
    Mean_per_intersection,
    SD_per_intersection,
    Lower_1SD,
    Upper_1SD
  )]
)

cat(
  "\nSaved:\n  ",
  out_all,
  "\n  ",
  out_global,
  "\n",
  sep = ""
)