#!/usr/bin/env Rscript

# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# DATE:   20260808
# AUTHOR: MZF
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#   Evaluate sample methylation similarity using continuous CpG methylation
#   levels.
#
#   Pairwise distance:
#
#       Mean Absolute Methylation Difference
#
#       D(i,j) = mean( | methylation_i - methylation_j | )
#
#   Heatmap similarity:
#
#       similarity = 1 - D
#
#   Analyses are performed independently for:
#
#       1) Autosomes
#       2) Chromosome 12
#
#   CpGs are retained only when methylation level is observed in ALL samples.
#
# INPUT:
#   compiledCpGs.methylationLevel.min5reads.tsv
#
# OUTPUT:
#   - Complete-case CpG methylation matrix
#   - Mean absolute methylation difference matrices
#   - Methylation similarity matrices
#   - All-sample heatmaps
#   - Male-only heatmaps
#   - PERMANOVA results
#   - PERMDISP results
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%

library(data.table)
library(pheatmap)
library(vegan)


# To start fresh ---------------------------------------------------------------

graphics.off()
rm(list = ls())


# Paths ------------------------------------------------------------------------

infile <- paste0(
  "/local/storage/Projects/ppar_emseq/analysis/",
  "011_emseq_pparae_muscle/02_differentialMethylation/",
  "01_DMC/01_DNMTools/data/sampleStructure/",
  "compiledCpGs.methylationLevel.min5reads.tsv"
)

out_dir <- paste0(
  "/local/storage/Projects/ppar_emseq/analysis/",
  "011_emseq_pparae_muscle/02_differentialMethylation/",
  "01_DMC/01_DNMTools/plots/methylatedLoci/Similarity_methylationLevel"
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# Parameters -------------------------------------------------------------------

SEX_CHROMOSOME <- "Parae_12"

N_PERM <- 9999

set.seed(20260808)


# Read merged methylation table ------------------------------------------------

# DNMTools merge -t -f produces a header containing only sample names,
# while data rows contain:
#
#   site + sample1 + sample2 + ... + sample12
#
# Therefore, read the header separately and assign column names manually.

header_line <- readLines(
  infile,
  n = 1
)

# Remove trailing tab from DNMTools header
header_line <- sub(
  "\t$",
  "",
  header_line
)

# Extract original sample names
raw_sample_names <- strsplit(
  header_line,
  "\t",
  fixed = TRUE
)[[1]]


# Read data without using the DNMTools header
dt <- fread(
  infile,
  skip = 1,
  header = FALSE,
  na.strings = "NA"
)


# Confirm expected number of columns:
# 1 site column + one column per sample
stopifnot(
  ncol(dt) == length(raw_sample_names) + 1
)


# Assign correct column names
setnames(
  dt,
  c(
    "site",
    raw_sample_names
  )
)


# Clean sample names ------------------------------------------------------------

clean_sample_names <- raw_sample_names

clean_sample_names <- sub(
  "^Sym\\.forSym\\.ppar",
  "",
  clean_sample_names
)

clean_sample_names <- sub(
  "\\.CpG_report\\.txt$",
  "",
  clean_sample_names
)


setnames(
  dt,
  old = raw_sample_names,
  new = clean_sample_names
)

names(dt)
print(names(dt))
head(dt)

# Parse CpG position ------------------------------------------------------------

site_parts <- tstrsplit(
  dt$site,
  ":",
  fixed = TRUE
)

if (length(site_parts) < 4) {
  stop(
    "Could not parse DNMTools site column. ",
    "Expected chromosome:position:strand:context"
  )
}

dt[, chr := site_parts[[1]]]
dt[, pos := as.integer(site_parts[[2]])]
dt[, strand := site_parts[[3]]]
dt[, context := site_parts[[4]]]

head (dt)

# Expected samples --------------------------------------------------------------

sample_cols <- c(
  "fmem001",
  "fmem002",
  "fmem003",
  
  "pmem004",
  "pmem005",
  "pmem006",
  
  "ymem007",
  "ymem008",
  "ymem009",
  
  "imem010",
  "imem011",
  "imem012"
)


# Confirm that all samples were found ------------------------------------------

missing_samples <- setdiff(
  sample_cols,
  names(dt)
)

if (length(missing_samples) > 0) {
  
  stop(
    "Missing sample columns: ",
    paste(
      missing_samples,
      collapse = ", "
    )
  )
}


# Reorder columns ---------------------------------------------------------------

setcolorder(
  dt,
  c(
    "site",
    "chr",
    "pos",
    "strand",
    "context",
    sample_cols
  )
)


# Confirm methylation values ----------------------------------------------------

sample_matrix <- as.matrix(
  dt[, ..sample_cols]
)

storage.mode(sample_matrix) <- "numeric"

invalid_values <- (
  !is.na(sample_matrix) &
    (
      sample_matrix < 0 |
        sample_matrix > 1
    )
)

if (any(invalid_values)) {
  
  stop(
    "Methylation levels outside the expected 0-1 range were found."
  )
}


# Metadata ---------------------------------------------------------------------

metadata <- data.frame(
  sample = sample_cols,
  stringsAsFactors = FALSE
)

metadata$sex <- ifelse(
  grepl("^fmem", metadata$sample),
  "female",
  "male"
)

metadata$phenotype <- ifelse(
  grepl("^fmem", metadata$sample),
  "female",
  ifelse(
    grepl("^imem", metadata$sample),
    "immaculata",
    ifelse(
      grepl("^pmem", metadata$sample),
      "parae",
      ifelse(
        grepl("^ymem", metadata$sample),
        "yellow",
        NA_character_
      )
    )
  )
)

metadata$male_morph <- ifelse(
  metadata$sex == "male",
  metadata$phenotype,
  NA_character_
)

metadata$sex <- factor(
  metadata$sex,
  levels = c(
    "female",
    "male"
  )
)

metadata$phenotype <- factor(
  metadata$phenotype,
  levels = c(
    "female",
    "immaculata",
    "parae",
    "yellow"
  )
)

metadata$male_morph <- factor(
  metadata$male_morph,
  levels = c(
    "immaculata",
    "parae",
    "yellow"
  )
)

rownames(metadata) <- metadata$sample


# Sanity checks ----------------------------------------------------------------

stopifnot(
  !anyNA(metadata$sex)
)

stopifnot(
  !anyNA(metadata$phenotype)
)


# Heatmap annotations -----------------------------------------------------------

sex_colors <- c(
  female = "#399957",
  male   = "#99397B"
)

phenotype_colors <- c(
  female      = "#399957",
  immaculata  = "#888888",
  parae       = "#804e9f",
  yellow      = "#fdd800"
)

male_morph_colors <- c(
  immaculata = "#888888",
  parae      = "#804e9f",
  yellow     = "#fdd800"
)

annotation <- metadata[
  ,
  c(
    "sex",
    "phenotype"
  ),
  drop = FALSE
]

annotation_colors <- list(
  sex = sex_colors,
  phenotype = phenotype_colors
)


# Male samples -----------------------------------------------------------------

male_samples <- metadata$sample[
  metadata$sex == "male"
]

annotation_males <- metadata[
  male_samples,
  "male_morph",
  drop = FALSE
]

annotation_colors_males <- list(
  male_morph = male_morph_colors
)


# Filter complete CpGs ----------------------------------------------------------
#
# IMPORTANT:
#
#   0  = valid observed unmethylated CpG
#   1  = valid observed fully methylated CpG
#   NA = insufficient reads / not observed
#
# Only CpGs containing NA in at least one sample are removed.

n_initial <- nrow(dt)

complete_rows <- complete.cases(
  dt[, ..sample_cols]
)

dt_complete <- dt[
  complete_rows
]

n_complete <- nrow(dt_complete)


cat(
  "\nComplete CpG filtering\n",
  "---------------------------------\n",
  "Initial CpGs:          ",
  format(
    n_initial,
    big.mark = ","
  ),
  "\n",
  "Complete CpGs:         ",
  format(
    n_complete,
    big.mark = ","
  ),
  "\n",
  "Removed due to NA:     ",
  format(
    n_initial - n_complete,
    big.mark = ","
  ),
  "\n\n",
  sep = ""
)


if (n_complete == 0) {
  stop(
    "No CpGs are observed in all 12 samples."
  )
}


# Save complete CpG database ----------------------------------------------------

complete_file <- file.path(
  dirname(infile),
  "compiledCpGs.methylationLevel.min5reads.complete.tsv"
)

fwrite(
  dt_complete[
    ,
    c(
      "chr",
      "pos",
      "strand",
      "context",
      sample_cols
    ),
    with = FALSE
  ],
  file = complete_file,
  sep = "\t",
  na = "NA"
)

cat(
  "Complete CpG matrix written to:\n",
  complete_file,
  "\n\n"
)


# Define genomic regions --------------------------------------------------------

# Whole nuclear genome:
# all Parae chromosomes, including Parae_12
#
# This excludes:
#   LambdaNEB
#   P_parae_Mitochondria
#   pUC19

dt_whole_genome <- dt_complete[
  grepl(
    "^Parae_",
    chr
  )
]


# Autosomes:
#   Parae chromosomes excluding Parae_12
#
# This automatically excludes:
#   LambdaNEB
#   P_parae_Mitochondria
#   pUC19

dt_autosomes <- dt_complete[
  grepl(
    "^Parae_",
    chr
  ) &
    chr != SEX_CHROMOSOME
]

dt_chr12 <- dt_complete[
  chr == SEX_CHROMOSOME
]


# Report region sizes -----------------------------------------------------------

cat(
  "Genome partitions\n",
  "---------------------------------\n"
)

cat(
  "Whole-genome complete CpGs: ",
  format(
    nrow(dt_whole_genome),
    big.mark = ","
  ),
  "\n"
)


cat(
  "Autosomal complete CpGs: ",
  format(
    nrow(dt_autosomes),
    big.mark = ","
  ),
  "\n"
)

cat(
  "Parae_12 complete CpGs:  ",
  format(
    nrow(dt_chr12),
    big.mark = ","
  ),
  "\n\n"
)


# FUNCTION: Mean Absolute Methylation Difference -------------------------------
#
# For samples i and j:
#
#   D(i,j) = mean(
#       abs(
#           methylation_i -
#           methylation_j
#       )
#   )
#
# Interpretation:
#
#   0.00 = identical methylation levels
#   0.05 = mean difference of 5 percentage points per CpG
#   1.00 = maximum possible difference

calculate_methylation_distance <- function(
    region_data,
    region_name
) {
  
  if (nrow(region_data) == 0) {
    
    stop(
      "No CpGs found for region: ",
      region_name
    )
  }
  
  methylation_matrix <- as.matrix(
    region_data[
      ,
      ..sample_cols
    ]
  )
  
  storage.mode(
    methylation_matrix
  ) <- "numeric"
  
  
  # Complete cases were already required globally
  if (anyNA(methylation_matrix)) {
    
    stop(
      "NA values remain in region: ",
      region_name
    )
  }
  
  
  n_sites <- nrow(
    methylation_matrix
  )
  
  
  # Manhattan distance is the SUM of absolute differences.
  # Dividing by the number of CpGs gives the MEAN absolute difference.
  
  methylation_distance <- dist(
    t(methylation_matrix),
    method = "manhattan"
  )
  
  methylation_distance[] <-
    methylation_distance[] /
    n_sites
  
  
  distance_matrix <- as.matrix(
    methylation_distance
  )
  
  
  # Convert distance into an intuitive similarity measure
  
  similarity_matrix <-
    1 -
    distance_matrix
  
  
  # Save distance matrix
  
  fwrite(
    as.data.table(
      distance_matrix,
      keep.rownames = "sample"
    ),
    file = file.path(
      out_dir,
      paste0(
        "MeanAbsMethDiff.",
        region_name,
        ".tsv"
      )
    ),
    sep = "\t"
  )
  
  
  # Save similarity matrix
  
  fwrite(
    as.data.table(
      similarity_matrix,
      keep.rownames = "sample"
    ),
    file = file.path(
      out_dir,
      paste0(
        "MethylationSimilarity.",
        region_name,
        ".tsv"
      )
    ),
    sep = "\t"
  )
  
  
  return(
    list(
      distance = methylation_distance,
      distance_matrix = distance_matrix,
      similarity = similarity_matrix,
      n_sites = n_sites
    )
  )
}


# FUNCTION: plot similarity heatmap --------------------------------------------

plot_similarity_heatmap <- function(
    result,
    region_name
) {
  
  similarity_matrix <- result$similarity
  
  distance_matrix <- result$distance_matrix
  
  
  # Cluster using actual mean absolute methylation difference
  
  sample_clustering <- hclust(
    as.dist(
      distance_matrix
    ),
    method = "complete"
  )
  
  
  # Heatmap color scale
  
  n_colors <- 100
  
  color_palette <- colorRampPalette(
    c(
      "black",
      "white"
    )
  )(
    n_colors
  )
  
  
  min_similarity <- min(
    similarity_matrix[
      upper.tri(
        similarity_matrix
      )
    ]
  )
  
  # Avoid duplicated breaks if every sample is identical
  
  if (
    !is.finite(min_similarity) ||
    min_similarity >= 1
  ) {
    
    min_similarity <- 0.999
  }
  
  
  pheatmap(
    similarity_matrix,
    
    cluster_rows = sample_clustering,
    cluster_cols = sample_clustering,
    
    annotation_row = annotation,
    annotation_col = annotation,
    
    annotation_colors = annotation_colors,
    
    color = color_palette,
    
    breaks = seq(
      min_similarity,
      1,
      length.out = n_colors + 1
    ),
    
    border_color = NA,
    
    main = paste0(
      "Methylation similarity: ",
      region_name,
      "\n",
      format(
        result$n_sites,
        big.mark = ","
      ),
      " complete CpGs"
    ),
    
    filename = file.path(
      out_dir,
      paste0(
        "Heatmap.MethylationSimilarity.",
        region_name,
        ".pdf"
      )
    ),
    
    width = 8,
    height = 7
  )
}


# FUNCTION: male-only similarity heatmap ---------------------------------------

plot_similarity_males <- function(
    result,
    region_name
) {
  
  male_similarity <- result$similarity[
    male_samples,
    male_samples,
    drop = FALSE
  ]
  
  male_distance <- result$distance_matrix[
    male_samples,
    male_samples,
    drop = FALSE
  ]
  
  
  # Cluster males using methylation distance
  
  male_clustering <- hclust(
    as.dist(
      male_distance
    ),
    method = "complete"
  )
  
  
  # Save male-only matrices
  
  fwrite(
    as.data.table(
      male_distance,
      keep.rownames = "sample"
    ),
    file = file.path(
      out_dir,
      paste0(
        "MeanAbsMethDiff.males.",
        region_name,
        ".tsv"
      )
    ),
    sep = "\t"
  )
  
  fwrite(
    as.data.table(
      male_similarity,
      keep.rownames = "sample"
    ),
    file = file.path(
      out_dir,
      paste0(
        "MethylationSimilarity.males.",
        region_name,
        ".tsv"
      )
    ),
    sep = "\t"
  )
  
  
  n_colors <- 100
  
  color_palette <- colorRampPalette(
    c(
      "black",
      "white"
    )
  )(
    n_colors
  )
  
  
  min_similarity <- min(
    male_similarity[
      upper.tri(
        male_similarity
      )
    ]
  )
  
  if (
    !is.finite(min_similarity) ||
    min_similarity >= 1
  ) {
    
    min_similarity <- 0.999
  }
  
  
  pheatmap(
    male_similarity,
    
    cluster_rows = male_clustering,
    cluster_cols = male_clustering,
    
    annotation_row = annotation_males,
    annotation_col = annotation_males,
    
    annotation_colors = annotation_colors_males,
    
    color = color_palette,
    
    breaks = seq(
      min_similarity,
      1,
      length.out = n_colors + 1
    ),
    
    border_color = NA,
    
    main = paste0(
      "Male morph methylation similarity: ",
      region_name,
      "\n",
      format(
        result$n_sites,
        big.mark = ","
      ),
      " complete CpGs"
    ),
    
    filename = file.path(
      out_dir,
      paste0(
        "Heatmap.MethylationSimilarity.males.",
        region_name,
        ".pdf"
      )
    ),
    
    width = 7,
    height = 6
  )
}


# FUNCTION: PERMANOVA + PERMDISP -----------------------------------------------

run_permutation_tests <- function(
    distance_matrix,
    samples,
    variable,
    region_name,
    analysis_name
) {
  
  analysis_distance <- as.dist(
    distance_matrix[
      samples,
      samples,
      drop = FALSE
    ]
  )
  
  analysis_metadata <- metadata[
    samples,
    ,
    drop = FALSE
  ]
  
  
  # Remove unused factor levels
  
  analysis_metadata[[variable]] <-
    droplevels(
      analysis_metadata[[variable]]
    )
  
  
  if (
    anyNA(
      analysis_metadata[[variable]]
    )
  ) {
    
    stop(
      "NA group assignments for ",
      analysis_name
    )
  }
  
  
  # --------------------------------------------------------------------------
  # PERMANOVA
  # --------------------------------------------------------------------------
  
  distance <- analysis_distance
  
  permanova_formula <- as.formula(
    paste(
      "distance ~",
      variable
    )
  )
  
  permanova_result <- adonis2(
    permanova_formula,
    data = analysis_metadata,
    permutations = N_PERM
  )
  
  
  permanova_table <- as.data.table(
    as.data.frame(
      permanova_result
    ),
    keep.rownames = "term"
  )
  
  
  fwrite(
    permanova_table,
    file = file.path(
      out_dir,
      paste0(
        "PERMANOVA.",
        region_name,
        ".",
        analysis_name,
        ".tsv"
      )
    ),
    sep = "\t"
  )
  
  
  # --------------------------------------------------------------------------
  # PERMDISP
  # --------------------------------------------------------------------------
  
  dispersion <- betadisper(
    analysis_distance,
    group = analysis_metadata[[variable]],
    type = "median"
  )
  
  
  dispersion_test <- permutest(
    dispersion,
    permutations = N_PERM
  )
  
  
  dispersion_table <- as.data.table(
    as.data.frame(
      dispersion_test$tab
    ),
    keep.rownames = "term"
  )
  
  
  fwrite(
    dispersion_table,
    file = file.path(
      out_dir,
      paste0(
        "PERMDISP.",
        region_name,
        ".",
        analysis_name,
        ".tsv"
      )
    ),
    sep = "\t"
  )
  
  
  # --------------------------------------------------------------------------
  # Mean distance to group median
  # --------------------------------------------------------------------------
  
  dispersion_values <- data.table(
    sample = samples,
    group = as.character(
      analysis_metadata[[variable]]
    ),
    distance_to_median = as.numeric(
      dispersion$distances
    )
  )
  
  
  dispersion_summary <- dispersion_values[
    ,
    .(
      mean_distance_to_median =
        mean(
          distance_to_median
        ),
      n = .N
    ),
    by = group
  ]
  
  
  fwrite(
    dispersion_summary,
    file = file.path(
      out_dir,
      paste0(
        "PERMDISP.meanDistance.",
        region_name,
        ".",
        analysis_name,
        ".tsv"
      )
    ),
    sep = "\t"
  )
  
  
  cat(
    "\n",
    region_name,
    " ~ ",
    analysis_name,
    "\n",
    "---------------------------------\n",
    sep = ""
  )
  
  print(
    permanova_result
  )
  
  print(
    dispersion_test
  )
}


# Calculate methylation distances ----------------------------------------------

result_whole_genome <- calculate_methylation_distance(
  dt_whole_genome,
  "whole_genome"
)

result_autosomes <- calculate_methylation_distance(
  dt_autosomes,
  "autosomes"
)

result_chr12 <- calculate_methylation_distance(
  dt_chr12,
  "Parae_12"
)


# All-sample heatmaps -----------------------------------------------------------

plot_similarity_heatmap(
  result_whole_genome,
  "whole_genome"
)

plot_similarity_heatmap(
  result_autosomes,
  "autosomes"
)

plot_similarity_heatmap(
  result_chr12,
  "Parae_12"
)


# Male-only heatmaps ------------------------------------------------------------

plot_similarity_males(
  result_whole_genome,
  "whole_genome"
)

plot_similarity_males(
  result_autosomes,
  "autosomes"
)

plot_similarity_males(
  result_chr12,
  "Parae_12"
)


# PERMANOVA / PERMDISP: whole genome -------------------------------------------

run_permutation_tests(
  result_whole_genome$distance_matrix,
  sample_cols,
  "phenotype",
  "whole_genome",
  "phenotype"
)

run_permutation_tests(
  result_whole_genome$distance_matrix,
  sample_cols,
  "sex",
  "whole_genome",
  "sex"
)

run_permutation_tests(
  result_whole_genome$distance_matrix,
  male_samples,
  "male_morph",
  "whole_genome",
  "male_morph"
)

# PERMANOVA / PERMDISP: autosomes ----------------------------------------------

run_permutation_tests(
  result_autosomes$distance_matrix,
  sample_cols,
  "phenotype",
  "autosomes",
  "phenotype"
)

run_permutation_tests(
  result_autosomes$distance_matrix,
  sample_cols,
  "sex",
  "autosomes",
  "sex"
)

run_permutation_tests(
  result_autosomes$distance_matrix,
  male_samples,
  "male_morph",
  "autosomes",
  "male_morph"
)


# PERMANOVA / PERMDISP: chromosome 12 ------------------------------------------

run_permutation_tests(
  result_chr12$distance_matrix,
  sample_cols,
  "phenotype",
  "Parae_12",
  "phenotype"
)

run_permutation_tests(
  result_chr12$distance_matrix,
  sample_cols,
  "sex",
  "Parae_12",
  "sex"
)

run_permutation_tests(
  result_chr12$distance_matrix,
  male_samples,
  "male_morph",
  "Parae_12",
  "male_morph"
)


cat(
  "\nDone.\n"
)



# Within -vs- Between test --------------------------------------------------------
# FUNCTION: within- vs between-group methylation distance ----------------------
#
# Tests whether samples belonging to the same group are more similar
# than samples belonging to different groups.
#
# Statistic:
#
#   delta = mean_between - mean_within
#
# Positive delta:
#   within-group samples have smaller methylation distances.
#
# Significance is evaluated by permuting group labels among samples while
# keeping the methylation-distance matrix unchanged.

test_within_between_distance <- function(
    distance_matrix,
    samples,
    variable,
    region_name,
    analysis_name,
    n_perm = 9999
) {
  
  # --------------------------------------------------------------------------
  # Subset distance matrix and metadata
  # --------------------------------------------------------------------------
  
  dmat <- distance_matrix[
    samples,
    samples,
    drop = FALSE
  ]
  
  groups <- metadata[
    samples,
    variable
  ]
  
  groups <- droplevels(groups)
  
  if (anyNA(groups)) {
    stop(
      "NA group assignments found for ",
      analysis_name
    )
  }
  
  
  # --------------------------------------------------------------------------
  # Extract each unique sample pair once
  # --------------------------------------------------------------------------
  
  pair_index <- which(
    upper.tri(dmat),
    arr.ind = TRUE
  )
  
  pair_table <- data.table(
    sample_1 = rownames(dmat)[pair_index[, 1]],
    sample_2 = colnames(dmat)[pair_index[, 2]],
    distance = dmat[pair_index]
  )
  
  
  # --------------------------------------------------------------------------
  # Add observed group labels
  # --------------------------------------------------------------------------
  
  group_lookup <- setNames(
    as.character(groups),
    samples
  )
  
  pair_table[
    ,
    group_1 := group_lookup[sample_1]
  ]
  
  pair_table[
    ,
    group_2 := group_lookup[sample_2]
  ]
  
  pair_table[
    ,
    comparison := ifelse(
      group_1 == group_2,
      "within",
      "between"
    )
  ]
  
  
  # --------------------------------------------------------------------------
  # Observed within- and between-group distances
  # --------------------------------------------------------------------------
  
  mean_within <- mean(
    pair_table[
      comparison == "within",
      distance
    ]
  )
  
  mean_between <- mean(
    pair_table[
      comparison == "between",
      distance
    ]
  )
  
  observed_delta <- (
    mean_between -
      mean_within
  )
  
  
  # --------------------------------------------------------------------------
  # Permutation test
  #
  # Randomly shuffle group labels among samples.
  # Group sizes remain unchanged.
  # --------------------------------------------------------------------------
  
  perm_delta <- numeric(
    n_perm
  )
  
  for (i in seq_len(n_perm)) {
    
    permuted_groups <- sample(
      groups,
      replace = FALSE
    )
    
    names(permuted_groups) <- samples
    
    same_group <- (
      permuted_groups[
        pair_table$sample_1
      ] ==
        permuted_groups[
          pair_table$sample_2
        ]
    )
    
    perm_mean_within <- mean(
      pair_table$distance[
        same_group
      ]
    )
    
    perm_mean_between <- mean(
      pair_table$distance[
        !same_group
      ]
    )
    
    perm_delta[i] <- (
      perm_mean_between -
        perm_mean_within
    )
  }
  
  
  # --------------------------------------------------------------------------
  # One-sided permutation P value
  #
  # Alternative:
  #   within-group distances are smaller than between-group distances
  # --------------------------------------------------------------------------
  
  p_value <- (
    1 +
      sum(
        perm_delta >= observed_delta
      )
  ) / (
    n_perm + 1
  )
  
  
  # --------------------------------------------------------------------------
  # Summary
  # --------------------------------------------------------------------------
  
  summary_table <- data.table(
    region = region_name,
    analysis = analysis_name,
    n_within_pairs = sum(
      pair_table$comparison == "within"
    ),
    n_between_pairs = sum(
      pair_table$comparison == "between"
    ),
    mean_within = mean_within,
    mean_between = mean_between,
    delta = observed_delta,
    n_permutations = n_perm,
    p_value = p_value
  )
  
  
  # Save summary
  fwrite(
    summary_table,
    file = file.path(
      out_dir,
      paste0(
        "WithinVsBetween.",
        region_name,
        ".",
        analysis_name,
        ".tsv"
      )
    ),
    sep = "\t"
  )
  
  
  # Save individual sample-pair distances
  fwrite(
    pair_table,
    file = file.path(
      out_dir,
      paste0(
        "PairDistances.",
        region_name,
        ".",
        analysis_name,
        ".tsv"
      )
    ),
    sep = "\t"
  )
  
  
  # --------------------------------------------------------------------------
  # Print result
  # --------------------------------------------------------------------------
  
  cat(
    "\nWithin vs between distance test\n",
    "---------------------------------\n",
    "Region:                 ", region_name, "\n",
    "Grouping:               ", analysis_name, "\n",
    "Within-group pairs:     ", sum(pair_table$comparison == "within"), "\n",
    "Between-group pairs:    ", sum(pair_table$comparison == "between"), "\n",
    "Mean within distance:   ", mean_within, "\n",
    "Mean between distance:  ", mean_between, "\n",
    "Delta (between-within): ", observed_delta, "\n",
    "Permutation P:          ", p_value, "\n\n",
    sep = ""
  )
  
  
  invisible(
    list(
      summary = summary_table,
      pairs = pair_table,
      perm_delta = perm_delta
    )
  )
}



# dentrogram -------------------------------------------------------------------
# Whole-genome hierarchical clustering tree -----------------------------------

whole_genome_tree <- hclust(
  as.dist(
    result_whole_genome$distance_matrix
  ),
  method = "complete"
)

pdf(
  file.path(
    out_dir,
    "Tree.MeanAbsMethDiff.whole_genome.pdf"
  ),
  width = 8,
  height = 6
)

plot(
  whole_genome_tree,
  main = "Whole-genome methylation similarity",
  xlab = "Sample",
  ylab = "Mean absolute methylation difference",
  sub = ""
)

dev.off()


# Whole-genome hierarchical clustering tree -----------------------------------
whole_genome_tree_average <- hclust(
  as.dist(result_whole_genome$distance_matrix),
  method = "average"
  # method = "ward.D2"
)

pdf(
  file.path(
    out_dir,
    "Tree.MeanAbsMethDiff.whole_genome-ward.D2.pdf"
  ),
  width = 8,
  height = 6
)

plot(
  whole_genome_tree_average,
  main = "Whole-genome methylation similarity",
  xlab = "Sample",
  ylab = "Mean absolute methylation difference",
  sub = ""
)

dev.off()

# Within- vs between-phenotype distances ---------------------------------------

within_between_whole <- test_within_between_distance(
  result_whole_genome$distance_matrix,
  sample_cols,
  "phenotype",
  "whole_genome",
  "phenotype"
)

within_between_autosomes <- test_within_between_distance(
  result_autosomes$distance_matrix,
  sample_cols,
  "phenotype",
  "autosomes",
  "phenotype"
)

within_between_chr12 <- test_within_between_distance(
  result_chr12$distance_matrix,
  sample_cols,
  "phenotype",
  "Parae_12",
  "phenotype"
)
# Within- vs between-male-morph distances --------------------------------------

within_between_males_whole <- test_within_between_distance(
  result_whole_genome$distance_matrix,
  male_samples,
  "male_morph",
  "whole_genome",
  "male_morph"
)

within_between_males_autosomes <- test_within_between_distance(
  result_autosomes$distance_matrix,
  male_samples,
  "male_morph",
  "autosomes",
  "male_morph"
)

within_between_males_chr12 <- test_within_between_distance(
  result_chr12$distance_matrix,
  male_samples,
  "male_morph",
  "Parae_12",
  "male_morph"
)