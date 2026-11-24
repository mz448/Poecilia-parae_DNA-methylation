#!/usr/bin/env Rscript

# DATE: 20260815
# AUTHOR: MZF
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#   Test whether the relationship between gene-feature methylation differentiation
#   and differential gene expression differs between autosomes and Chromosome 12,
#   and determine whether the observed difference can be explained by the larger
#   number of autosomal genes or by differences in |Delta methylation| distributions.
#
# PROCEDURE:
#   1) QUESTION: Does methylation-expression coupling differ between autosomes
#      and Chromosome 12?
#      HYPOTHESIS: Methylation differentiation is more strongly coupled to gene-
#      expression divergence on autosomes than on Chromosome 12.
#      APPROACH: Test the |Delta methylation| × chromosome interaction.
#      PREDICTION: Positive autosomal slope, weaker/absent Chromosome 12 slope,
#      and a significant interaction.
#
#   2) QUESTION: Is the autosomal pattern caused by its larger number of genes?
#      HYPOTHESIS: The positive autosomal relationship persists at the smaller
#      Chromosome 12 sample size.
#      APPROACH: Downsample autosomal genes to n = Chromosome 12 and refit the
#      regression N_RESAMPLE times.
#      PREDICTION: Downsampled autosomal slopes remain predominantly positive.
#
#   3) QUESTION: Is the chromosome difference caused by different ranges of
#      methylation differentiation?
#      HYPOTHESIS: The autosomal relationship persists after matching both gene
#      number and the |Delta methylation| distribution to Chromosome 12.
#      APPROACH: Stratified autosomal resampling within Chromosome 12-derived
#      | Delta methylation| quantile bins.
#      PREDICTION: Matched autosomal slopes remain stronger than Chromosome 12.
#
# ANALYSIS:
#   X = |mean methylation morph A - mean methylation morph B|
#   Y = |log2FoldChange|
#
#   Features:
#     - u2000
#     - geneBody
#     - d2000
#     - geneBody_intron
#     - geneBody_exon
#
#   Contrasts:
#     - i_vs_y_01
#     - p_vs_i_01
#     - y_vs_p_01
#     - f_vs_i
#     - f_vs_p
#     - f_vs_y
#
# FILTERING:
#   [NA]  Retain only genes overlapping at least one VMR. <<< (FILTER NOT APPLYED!!) Uncomment lines 551-554 to apply this filter 
#   [x]  Do not filter genes by DEG significance.
#   [x]  Do not filter or weight by coverage.
#   [x]  Remove missing data independently within each contrast.
#
# STATISTICS:
#   Primary test:
#       |log2FC| ~ |Delta methylation| * genomic_partition
#
#   The interaction P-value tests whether the autosomal and Chromosome 12
#   regression slopes differ. BH FDR correction is applied across the # of
#   feature × contrast interaction tests.
#
#   Resampling results are treated as sensitivity/robustness analyses rather
#   than as replacement inferential P-values.
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%

# 1) Libraries ------------------------------------------------------------------

library(tidyverse)


# 2) Inputs and outputs ----------------------------------------------------------

METH_FILE <- "meth.combined.tsv"

DEG_FILE <- "Muscle_real-and-shuffled_combined_DEGs_CPMfilter_labeled.tsv"

VMR_FILE <- "VMR_diff0.overlap_to_mRNA.tsv"


OUTDIR <- "../plots/02_Autosome-vs-Ch12_methylation-DGE_sensitivity_AllGenes-tmp"

dir.create(
  OUTDIR,
  showWarnings = FALSE,
  recursive = TRUE
)


# Resampling parameters
N_RESAMPLE <- 5000
N_X_BINS <- 10
RANDOM_SEED <- 20260815


# Features to analyze
FEATURES <- c(
  # "u2000",
  "geneBody"
  # "d2000",
  # "geneBody_intron",
  # "geneBody_exon"
)


# Contrast definitions
CONTRAST_INFO <- tribble(
  ~contrast,    ~morph_A,       ~morph_B,       ~l2fc_column,
  "i_vs_y_01",  "immaculata",   "yellow",       "i_vs_y_01_l2fc",
  "p_vs_i_01",  "parae",        "immaculata",   "p_vs_i_01_l2fc",
  "y_vs_p_01",  "yellow",       "parae",        "y_vs_p_01_l2fc",
  "f_vs_i",     "female",       "immaculata",   "f_vs_i_l2fc",
  "f_vs_p",     "female",       "parae",        "f_vs_p_l2fc",
  "f_vs_y",     "female",       "yellow",       "f_vs_y_l2fc"
)


# 3) Read input tables -----------------------------------------------------------

meth <- read_tsv(
  METH_FILE,
  show_col_types = FALSE,
  na = c("NA", "NaN", "")
)

deg <- read_tsv(
  DEG_FILE,
  show_col_types = FALSE,
  na = c("NA", "NaN", "")
)

vmr_overlap <- read_tsv(
  VMR_FILE,
  show_col_types = FALSE,
  na = c("NA", "NaN", "")
)


# 4) Check required columns ------------------------------------------------------

required_meth_columns <- c(
  "chr",
  "start",
  "end",
  "gene",
  "feature",
  "chromosome_type",
  "meth.morph.female",
  "meth.morph.immaculata",
  "meth.morph.parae",
  "meth.morph.yellow"
)

required_deg_columns <- c(
  "gene_id",
  "gene_name",
  CONTRAST_INFO$l2fc_column
)

required_vmr_columns <- c(
  "gene"
)


missing_meth_columns <- setdiff(
  required_meth_columns,
  colnames(meth)
)

missing_deg_columns <- setdiff(
  required_deg_columns,
  colnames(deg)
)

missing_vmr_columns <- setdiff(
  required_vmr_columns,
  colnames(vmr_overlap)
)


if (length(missing_meth_columns) > 0) {
  stop(
    "Missing required columns from methylation table:\n",
    paste(missing_meth_columns, collapse = "\n")
  )
}


if (length(missing_deg_columns) > 0) {
  stop(
    "Missing required columns from DEG table:\n",
    paste(missing_deg_columns, collapse = "\n")
  )
}


if (length(missing_vmr_columns) > 0) {
  stop(
    "Missing required columns from VMR table:\n",
    paste(missing_vmr_columns, collapse = "\n")
  )
}


# 5) Select features and VMR-associated genes ----------------------------------

meth_selected <- meth %>%
  filter(
    feature %in% FEATURES
  )


message(
  "Rows retained for selected features: ",
  nrow(meth_selected)
)


vmr_genes <- vmr_overlap %>%
  filter(
    !is.na(gene),
    gene != ""
  ) %>%
  distinct(
    gene
  ) %>%
  arrange(
    gene
  )


message(
  "Unique genes overlapping at least one VMR: ",
  nrow(vmr_genes)
)


write_tsv(
  vmr_genes,
  file.path(
    OUTDIR,
    "VMR-overlapping_genes.tsv"
  )
)


# 6) Collapse multiple intervals to one gene × feature --------------------------

meth_duplicate_counts <- meth_selected %>%
  count(
    gene,
    feature,
    name = "n_intervals"
  ) %>%
  arrange(
    feature,
    desc(n_intervals),
    gene
  )


write_tsv(
  meth_duplicate_counts,
  file.path(
    OUTDIR,
    "methylation_gene-feature_interval_counts.tsv"
  )
)


meth_duplicates <- meth_duplicate_counts %>%
  filter(
    n_intervals > 1
  )


write_tsv(
  meth_duplicates,
  file.path(
    OUTDIR,
    "methylation_gene-feature_duplicates.tsv"
  )
)


message(
  "Gene × feature combinations with multiple intervals: ",
  nrow(meth_duplicates)
)


chromosome_conflicts <- meth_selected %>%
  group_by(
    gene,
    feature
  ) %>%
  summarise(
    n_chr = n_distinct(chr),
    chromosomes = paste(
      sort(unique(chr)),
      collapse = ","
    ),
    .groups = "drop"
  ) %>%
  filter(
    n_chr > 1
  )


write_tsv(
  chromosome_conflicts,
  file.path(
    OUTDIR,
    "methylation_gene-feature_chromosome_conflicts.tsv"
  )
)


if (nrow(chromosome_conflicts) > 0) {
  stop(
    "Some gene × feature combinations occur on multiple chromosomes. ",
    "See methylation_gene-feature_chromosome_conflicts.tsv"
  )
} else {
  message(
    "Chromosome consistency check passed."
  )
}


mean_nonNA <- function(x) {
  if (all(is.na(x))) {
    return(NA_real_)
  }
  
  mean(
    x,
    na.rm = TRUE
  )
}


meth_gene_feature <- meth_selected %>%
  group_by(
    gene,
    feature
  ) %>%
  summarise(
    chr = first(chr),
    chromosome_type = first(chromosome_type),
    n_intervals = n(),
    feature_span_start = min(start, na.rm = TRUE),
    feature_span_end = max(end, na.rm = TRUE),
    meth.morph.female = mean_nonNA(meth.morph.female),
    meth.morph.immaculata = mean_nonNA(meth.morph.immaculata),
    meth.morph.parae = mean_nonNA(meth.morph.parae),
    meth.morph.yellow = mean_nonNA(meth.morph.yellow),
    n_nonNA.female = sum(!is.na(meth.morph.female)),
    n_nonNA.immaculata = sum(!is.na(meth.morph.immaculata)),
    n_nonNA.parae = sum(!is.na(meth.morph.parae)),
    n_nonNA.yellow = sum(!is.na(meth.morph.yellow)),
    .groups = "drop"
  ) %>%
  mutate(
    genomic_partition = case_when(
      chr == "Parae_12" ~ "Chromosome_12",
      chromosome_type == "Autosome" ~ "Autosome",
      TRUE ~ NA_character_
    )
  )


excluded_partition <- meth_gene_feature %>%
  filter(
    is.na(genomic_partition)
  )


write_tsv(
  excluded_partition,
  file.path(
    OUTDIR,
    "methylation_gene-feature.excluded_chromosomes.tsv"
  )
)


message(
  "Gene × feature combinations outside Autosome/Parae_12: ",
  nrow(excluded_partition)
)


meth_gene_feature <- meth_gene_feature %>%
  filter(
    !is.na(genomic_partition)
  ) %>%
  mutate(
    genomic_partition = factor(
      genomic_partition,
      levels = c(
        "Autosome",
        "Chromosome_12"
      )
    )
  )


write_tsv(
  meth_gene_feature,
  file.path(
    OUTDIR,
    "methylation_gene-feature.collapsed_mean.tsv"
  )
)


stopifnot(
  !anyDuplicated(
    meth_gene_feature[
      c(
        "gene",
        "feature"
      )
    ]
  )
)


# 7) Check DEG gene_id uniqueness ------------------------------------------------

deg_duplicates <- deg %>%
  count(
    gene_id,
    name = "n_rows"
  ) %>%
  filter(
    n_rows > 1
  ) %>%
  arrange(
    desc(n_rows),
    gene_id
  )


write_tsv(
  deg_duplicates,
  file.path(
    OUTDIR,
    "DEG_gene_id_duplicates.tsv"
  )
)


if (nrow(deg_duplicates) > 0) {
  stop(
    "DEG gene_id values are not unique. ",
    "See DEG_gene_id_duplicates.tsv"
  )
} else {
  message(
    "DEG uniqueness check passed: gene_id values are unique."
  )
}


# 8) Build gene × feature × contrast analysis table -----------------------------

analysis_list <- vector(
  "list",
  nrow(CONTRAST_INFO)
)


for (i in seq_len(nrow(CONTRAST_INFO))) {
  contrast <- CONTRAST_INFO$contrast[i]
  morph_A <- CONTRAST_INFO$morph_A[i]
  morph_B <- CONTRAST_INFO$morph_B[i]
  l2fc_col <- CONTRAST_INFO$l2fc_column[i]
  
  meth_A_col <- paste0(
    "meth.morph.",
    morph_A
  )
  
  meth_B_col <- paste0(
    "meth.morph.",
    morph_B
  )
  
  
  analysis_list[[i]] <- meth_gene_feature %>%
    transmute(
      chr,
      feature_span_start,
      feature_span_end,
      gene,
      feature,
      chromosome_type,
      genomic_partition,
      n_intervals,
      contrast = contrast,
      morph_A = morph_A,
      morph_B = morph_B,
      meth_A = .data[[meth_A_col]],
      meth_B = .data[[meth_B_col]],
      abs_delta_meth = abs(
        .data[[meth_A_col]] -
          .data[[meth_B_col]]
      )
    ) %>%
    left_join(
      deg %>%
        transmute(
          gene_id,
          gene_name,
          log2FC = .data[[l2fc_col]]
        ),
      by = c(
        "gene" = "gene_id"
      )
    ) %>%
    mutate(
      abs_log2FC = abs(log2FC)
    )
}


analysis_all <- bind_rows(
  analysis_list
) %>%
  mutate(
    feature = factor(
      feature,
      levels = FEATURES
    ),
    contrast = factor(
      contrast,
      levels = CONTRAST_INFO$contrast
    )
  )

# Apply the VMR-feature overlap filter ---------------------------------------
analysis_complete <- analysis_all %>%

  filter(
    !is.na(meth_A),
    !is.na(meth_B),
    !is.na(log2FC),
    !is.na(abs_delta_meth),
    !is.na(abs_log2FC)
  )


write_tsv(
  analysis_complete,
  file.path(
    OUTDIR,
    "Autosome-vs-Ch12.analysis_complete.tsv"
  )
)


sample_counts <- analysis_complete %>%
  group_by(
    genomic_partition,
    feature,
    contrast
  ) %>%
  summarise(
    n_genes = n_distinct(gene),
    .groups = "drop"
  )


write_tsv(
  sample_counts,
  file.path(
    OUTDIR,
    "Autosome-vs-Ch12.sample_counts.tsv"
  )
)


# Chromosome-specific regression R-squared ------------------------------

partition_r2 <- analysis_complete %>%
  group_by(
    feature,
    contrast,
    genomic_partition
  ) %>%
  group_modify(
    ~ {
      fit <- lm(
        abs_log2FC ~ abs_delta_meth,
        data = .x
      )
      
      tibble(
        n_genes = nrow(.x),
        r_squared = summary(fit)$r.squared,
        adjusted_r_squared = summary(fit)$adj.r.squared,
        slope = unname(coef(fit)[["abs_delta_meth"]])
      )
    }
  ) %>%
  ungroup()

print(partition_r2)

write_tsv(
  partition_r2,
  file.path(
    OUTDIR,
    "06_chromosome_specific_R2.tsv"
  )
)

# Maximum R-squared for each genomic partition
partition_r2 %>%
  group_by(genomic_partition) %>%
  slice_max(r_squared, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  print()

# 9) Helper functions ------------------------------------------------------------

fast_lm_values <- function(x, y) {
  keep <- is.finite(x) & is.finite(y)
  x <- x[keep]
  y <- y[keep]
  
  n_obs <- length(x)
  
  if (
    n_obs < 3 ||
    length(unique(x)) < 2 ||
    length(unique(y)) < 2
  ) {
    return(
      c(
        n = n_obs,
        intercept = NA_real_,
        slope = NA_real_,
        pearson_r = NA_real_,
        r_squared = NA_real_,
        p_value = NA_real_
      )
    )
  }
  
  x_var <- var(x)
  r <- cor(
    x,
    y,
    method = "pearson"
  )
  
  slope <- cov(x, y) / x_var
  intercept <- mean(y) - slope * mean(x)
  r_squared <- r^2
  
  if (abs(r) >= 1) {
    p_value <- 0
  } else {
    t_value <- r * sqrt(
      (n_obs - 2) /
        (1 - r^2)
    )
    
    p_value <- 2 * pt(
      abs(t_value),
      df = n_obs - 2,
      lower.tail = FALSE
    )
  }
  
  c(
    n = n_obs,
    intercept = intercept,
    slope = slope,
    pearson_r = r,
    r_squared = r_squared,
    p_value = p_value
  )
}


format_plot_p <- function(x) {
  case_when(
    is.na(x) ~ "NA",
    x < 0.0001 ~ "<0.0001",
    TRUE ~ formatC(
      x,
      format = "f",
      digits = 4
    )
  )
}


# 10) Primary test: chromosome × methylation interaction ------------------------

# Model:
#
#   |log2FC| ~ |Delta methylation| * genomic_partition
#
# With Autosome as the reference:
#
#   beta_abs_delta_meth = autosomal slope
#
#   beta_interaction =
#       Chromosome 12 slope - autosomal slope
#
# Therefore, the interaction P-value directly tests whether the two
# chromosome-specific slopes differ.

interaction_stats <- analysis_complete %>%
  group_by(
    feature,
    contrast
  ) %>%
  group_modify(
    ~ {
      dat <- .x %>%
        mutate(
          genomic_partition = factor(
            genomic_partition,
            levels = c(
              "Autosome",
              "Chromosome_12"
            )
          )
        )
      
      n_auto <- sum(
        dat$genomic_partition == "Autosome"
      )
      
      n_ch12 <- sum(
        dat$genomic_partition == "Chromosome_12"
      )
      
      
      if (
        n_auto < 3 ||
        n_ch12 < 3 ||
        n_distinct(dat$abs_delta_meth) < 2 ||
        n_distinct(dat$abs_log2FC) < 2
      ) {
        return(
          tibble(
            n_autosome = n_auto,
            n_ch12 = n_ch12,
            autosome_slope = NA_real_,
            autosome_slope_CI_low = NA_real_,
            autosome_slope_CI_high = NA_real_,
            autosome_slope_p = NA_real_,
            ch12_slope = NA_real_,
            ch12_slope_CI_low = NA_real_,
            ch12_slope_CI_high = NA_real_,
            ch12_slope_p = NA_real_,
            slope_difference_Ch12_minus_Auto = NA_real_,
            interaction_p_value = NA_real_,
            model_r_squared = NA_real_
          )
        )
      }
      
      
      fit <- lm(
        abs_log2FC ~ abs_delta_meth * genomic_partition,
        data = dat
      )
      
      fit_summary <- summary(
        fit
      )
      
      coefs <- coef(
        fit
      )
      
      coef_table <- coef(
        fit_summary
      )
      
      vc <- vcov(
        fit
      )
      
      interaction_name <- "abs_delta_meth:genomic_partitionChromosome_12"
      
      autosome_slope <- unname(
        coefs[["abs_delta_meth"]]
      )
      
      slope_difference <- unname(
        coefs[[interaction_name]]
      )
      
      ch12_slope <- autosome_slope + slope_difference
      
      autosome_se <- sqrt(
        vc[
          "abs_delta_meth",
          "abs_delta_meth"
        ]
      )
      
      ch12_se <- sqrt(
        vc[
          "abs_delta_meth",
          "abs_delta_meth"
        ] +
          vc[
            interaction_name,
            interaction_name
          ] +
          2 * vc[
            "abs_delta_meth",
            interaction_name
          ]
      )
      
      df_resid <- df.residual(
        fit
      )
      
      t_critical <- qt(
        0.975,
        df = df_resid
      )
      
      ch12_t <- ch12_slope / ch12_se
      
      ch12_p <- 2 * pt(
        abs(ch12_t),
        df = df_resid,
        lower.tail = FALSE
      )
      
      
      tibble(
        n_autosome = n_auto,
        n_ch12 = n_ch12,
        
        autosome_slope = autosome_slope,
        autosome_slope_CI_low = autosome_slope - t_critical * autosome_se,
        autosome_slope_CI_high = autosome_slope + t_critical * autosome_se,
        autosome_slope_p = coef_table[
          "abs_delta_meth",
          "Pr(>|t|)"
        ],
        
        ch12_slope = ch12_slope,
        ch12_slope_CI_low = ch12_slope - t_critical * ch12_se,
        ch12_slope_CI_high = ch12_slope + t_critical * ch12_se,
        ch12_slope_p = ch12_p,
        
        slope_difference_Ch12_minus_Auto = slope_difference,
        
        interaction_p_value = coef_table[
          interaction_name,
          "Pr(>|t|)"
        ],
        
        model_r_squared = fit_summary$r.squared
      )
    }
  ) %>%
  ungroup() %>%
  mutate(
    interaction_p_adj_BH = p.adjust(
      interaction_p_value,
      method = "BH"
    ),
    autosome_slope_p_adj_BH = p.adjust(
      autosome_slope_p,
      method = "BH"
    ),
    ch12_slope_p_adj_BH = p.adjust(
      ch12_slope_p,
      method = "BH"
    )
  )


write_tsv(
  interaction_stats,
  file.path(
    OUTDIR,
    "01_Autosome-vs-Ch12.interaction_stats.tsv"
  )
)


# 11) Compare |Delta methylation| distributions ---------------------------------

x_distribution_summary <- analysis_complete %>%
  group_by(
    feature,
    contrast,
    genomic_partition
  ) %>%
  summarise(
    n = n(),
    mean_abs_delta_meth = mean(abs_delta_meth),
    sd_abs_delta_meth = sd(abs_delta_meth),
    median_abs_delta_meth = median(abs_delta_meth),
    IQR_abs_delta_meth = IQR(abs_delta_meth),
    min_abs_delta_meth = min(abs_delta_meth),
    max_abs_delta_meth = max(abs_delta_meth),
    .groups = "drop"
  )


write_tsv(
  x_distribution_summary,
  file.path(
    OUTDIR,
    "02_absDeltaMeth_distribution_summary.tsv"
  )
)


x_distribution_tests <- analysis_complete %>%
  group_by(
    feature,
    contrast
  ) %>%
  group_modify(
    ~ {
      auto_x <- .x %>%
        filter(
          genomic_partition == "Autosome"
        ) %>%
        pull(
          abs_delta_meth
        )
      
      ch12_x <- .x %>%
        filter(
          genomic_partition == "Chromosome_12"
        ) %>%
        pull(
          abs_delta_meth
        )
      
      
      if (
        length(auto_x) < 2 ||
        length(ch12_x) < 2
      ) {
        return(
          tibble(
            KS_D = NA_real_,
            KS_p_value = NA_real_,
            Wilcoxon_p_value = NA_real_
          )
        )
      }
      
      
      ks_result <- suppressWarnings(
        ks.test(
          auto_x,
          ch12_x,
          exact = FALSE
        )
      )
      
      wilcox_result <- suppressWarnings(
        wilcox.test(
          auto_x,
          ch12_x,
          exact = FALSE
        )
      )
      
      
      tibble(
        KS_D = unname(
          ks_result$statistic
        ),
        KS_p_value = ks_result$p.value,
        Wilcoxon_p_value = wilcox_result$p.value
      )
    }
  ) %>%
  ungroup() %>%
  mutate(
    KS_p_adj_BH = p.adjust(
      KS_p_value,
      method = "BH"
    ),
    Wilcoxon_p_adj_BH = p.adjust(
      Wilcoxon_p_value,
      method = "BH"
    )
  )


write_tsv(
  x_distribution_tests,
  file.path(
    OUTDIR,
    "02_absDeltaMeth_distribution_tests.tsv"
  )
)


# 12) Sensitivity analysis 1: match autosomal n to Chromosome 12 ----------------

set.seed(
  RANDOM_SEED
)


run_matched_n <- function(dat, n_resample) {
  feature_i <- as.character(
    unique(dat$feature)
  )[1]
  
  contrast_i <- as.character(
    unique(dat$contrast)
  )[1]
  
  auto <- dat %>%
    filter(
      genomic_partition == "Autosome"
    )
  
  ch12 <- dat %>%
    filter(
      genomic_partition == "Chromosome_12"
    )
  
  n_auto <- nrow(
    auto
  )
  
  n_ch12 <- nrow(
    ch12
  )
  
  observed_auto <- fast_lm_values(
    auto$abs_delta_meth,
    auto$abs_log2FC
  )
  
  observed_ch12 <- fast_lm_values(
    ch12$abs_delta_meth,
    ch12$abs_log2FC
  )
  
  
  if (
    n_ch12 < 3 ||
    n_auto < n_ch12
  ) {
    return(
      tibble(
        feature = feature_i,
        contrast = contrast_i,
        iteration = integer(),
        n_autosome_available = integer(),
        n_ch12 = integer(),
        observed_autosome_slope = numeric(),
        observed_ch12_slope = numeric(),
        slope = numeric(),
        pearson_r = numeric(),
        r_squared = numeric(),
        p_value = numeric()
      )
    )
  }
  
  
  slope <- rep(
    NA_real_,
    n_resample
  )
  
  pearson_r <- rep(
    NA_real_,
    n_resample
  )
  
  r_squared <- rep(
    NA_real_,
    n_resample
  )
  
  p_value <- rep(
    NA_real_,
    n_resample
  )
  
  
  for (iter in seq_len(n_resample)) {
    sampled_index <- sample.int(
      n_auto,
      size = n_ch12,
      replace = FALSE
    )
    
    stats <- fast_lm_values(
      auto$abs_delta_meth[sampled_index],
      auto$abs_log2FC[sampled_index]
    )
    
    slope[iter] <- stats[["slope"]]
    pearson_r[iter] <- stats[["pearson_r"]]
    r_squared[iter] <- stats[["r_squared"]]
    p_value[iter] <- stats[["p_value"]]
  }
  
  
  tibble(
    feature = feature_i,
    contrast = contrast_i,
    iteration = seq_len(n_resample),
    n_autosome_available = n_auto,
    n_ch12 = n_ch12,
    observed_autosome_slope = observed_auto[["slope"]],
    observed_ch12_slope = observed_ch12[["slope"]],
    slope = slope,
    pearson_r = pearson_r,
    r_squared = r_squared,
    p_value = p_value
  )
}


analysis_groups <- analysis_complete %>%
  group_by(
    feature,
    contrast
  ) %>%
  group_split(
    .keep = TRUE
  )


downsample_n_iterations <- map_dfr(
  analysis_groups,
  run_matched_n,
  n_resample = N_RESAMPLE
)


write_tsv(
  downsample_n_iterations,
  file.path(
    OUTDIR,
    "03_downsample_n.iterations.tsv"
  )
)


downsample_n_summary <- downsample_n_iterations %>%
  group_by(
    feature,
    contrast
  ) %>%
  summarise(
    n_resamples = sum(!is.na(slope)),
    n_autosome_available = first(n_autosome_available),
    n_ch12 = first(n_ch12),
    observed_autosome_slope = first(observed_autosome_slope),
    observed_ch12_slope = first(observed_ch12_slope),
    mean_downsampled_autosome_slope = mean(slope, na.rm = TRUE),
    median_downsampled_autosome_slope = median(slope, na.rm = TRUE),
    slope_CI_2.5 = quantile(slope, 0.025, na.rm = TRUE),
    slope_CI_97.5 = quantile(slope, 0.975, na.rm = TRUE),
    proportion_slope_positive = mean(slope > 0, na.rm = TRUE),
    proportion_slope_greater_than_observed_Ch12 = mean(
      slope > first(observed_ch12_slope),
      na.rm = TRUE
    ),
    proportion_raw_p_lt_0.05 = mean(
      p_value < 0.05,
      na.rm = TRUE
    ),
    median_r_squared = median(
      r_squared,
      na.rm = TRUE
    ),
    .groups = "drop"
  )


write_tsv(
  downsample_n_summary,
  file.path(
    OUTDIR,
    "03_downsample_n.summary.tsv"
  )
)


# 13) Sensitivity analysis 2: match n and |Delta methylation| distribution -------

prepare_x_strata <- function(auto_x, ch12_x, max_bins) {
  for (n_bins_try in seq(max_bins, 2, by = -1)) {
    breaks <- unique(
      as.numeric(
        quantile(
          ch12_x,
          probs = seq(
            0,
            1,
            length.out = n_bins_try + 1
          ),
          na.rm = TRUE,
          type = 8
        )
      )
    )
    
    if (length(breaks) < 3) {
      next
    }
    
    
    ch12_bin <- cut(
      ch12_x,
      breaks = breaks,
      include.lowest = TRUE,
      labels = FALSE
    )
    
    auto_bin <- cut(
      auto_x,
      breaks = breaks,
      include.lowest = TRUE,
      labels = FALSE
    )
    
    
    n_bins_actual <- length(breaks) - 1
    
    ch12_counts <- table(
      factor(
        ch12_bin,
        levels = seq_len(n_bins_actual)
      )
    )
    
    auto_counts <- table(
      factor(
        auto_bin,
        levels = seq_len(n_bins_actual)
      )
    )
    
    
    if (
      all(
        as.integer(auto_counts) >=
        as.integer(ch12_counts)
      )
    ) {
      return(
        list(
          breaks = breaks,
          auto_bin = auto_bin,
          ch12_bin = ch12_bin,
          ch12_counts = as.integer(ch12_counts),
          n_bins_used = n_bins_actual
        )
      )
    }
  }
  
  
  NULL
}


run_matched_n_and_x <- function(dat, n_resample, max_bins) {
  feature_i <- as.character(
    unique(dat$feature)
  )[1]
  
  contrast_i <- as.character(
    unique(dat$contrast)
  )[1]
  
  auto <- dat %>%
    filter(
      genomic_partition == "Autosome"
    )
  
  ch12 <- dat %>%
    filter(
      genomic_partition == "Chromosome_12"
    )
  
  n_auto <- nrow(
    auto
  )
  
  n_ch12 <- nrow(
    ch12
  )
  
  observed_auto <- fast_lm_values(
    auto$abs_delta_meth,
    auto$abs_log2FC
  )
  
  observed_ch12 <- fast_lm_values(
    ch12$abs_delta_meth,
    ch12$abs_log2FC
  )
  
  
  if (
    n_ch12 < 3 ||
    n_auto < n_ch12
  ) {
    return(
      tibble(
        feature = feature_i,
        contrast = contrast_i,
        iteration = integer(),
        match_status = character(),
        n_bins_used = integer(),
        n_autosome_available = integer(),
        n_ch12 = integer(),
        observed_autosome_slope = numeric(),
        observed_ch12_slope = numeric(),
        slope = numeric(),
        pearson_r = numeric(),
        r_squared = numeric(),
        p_value = numeric(),
        sampled_x_mean = numeric(),
        sampled_x_sd = numeric(),
        mean_abs_sorted_x_difference = numeric()
      )
    )
  }
  
  
  strata <- prepare_x_strata(
    auto$abs_delta_meth,
    ch12$abs_delta_meth,
    max_bins = max_bins
  )
  
  
  if (is.null(strata)) {
    return(
      tibble(
        feature = feature_i,
        contrast = contrast_i,
        iteration = NA_integer_,
        match_status = "No feasible stratified match",
        n_bins_used = NA_integer_,
        n_autosome_available = n_auto,
        n_ch12 = n_ch12,
        observed_autosome_slope = observed_auto[["slope"]],
        observed_ch12_slope = observed_ch12[["slope"]],
        slope = NA_real_,
        pearson_r = NA_real_,
        r_squared = NA_real_,
        p_value = NA_real_,
        sampled_x_mean = NA_real_,
        sampled_x_sd = NA_real_,
        mean_abs_sorted_x_difference = NA_real_
      )
    )
  }
  
  
  slope <- rep(
    NA_real_,
    n_resample
  )
  
  pearson_r <- rep(
    NA_real_,
    n_resample
  )
  
  r_squared <- rep(
    NA_real_,
    n_resample
  )
  
  p_value <- rep(
    NA_real_,
    n_resample
  )
  
  sampled_x_mean <- rep(
    NA_real_,
    n_resample
  )
  
  sampled_x_sd <- rep(
    NA_real_,
    n_resample
  )
  
  mean_abs_sorted_x_difference <- rep(
    NA_real_,
    n_resample
  )
  
  
  for (iter in seq_len(n_resample)) {
    sampled_index <- integer(
      0
    )
    
    
    for (bin_i in seq_len(strata$n_bins_used)) {
      n_needed <- strata$ch12_counts[bin_i]
      
      if (n_needed == 0) {
        next
      }
      
      candidate_index <- which(
        strata$auto_bin == bin_i
      )
      
      sampled_index <- c(
        sampled_index,
        sample(
          candidate_index,
          size = n_needed,
          replace = FALSE
        )
      )
    }
    
    
    sampled_x <- auto$abs_delta_meth[
      sampled_index
    ]
    
    sampled_y <- auto$abs_log2FC[
      sampled_index
    ]
    
    stats <- fast_lm_values(
      sampled_x,
      sampled_y
    )
    
    slope[iter] <- stats[["slope"]]
    pearson_r[iter] <- stats[["pearson_r"]]
    r_squared[iter] <- stats[["r_squared"]]
    p_value[iter] <- stats[["p_value"]]
    
    sampled_x_mean[iter] <- mean(
      sampled_x
    )
    
    sampled_x_sd[iter] <- sd(
      sampled_x
    )
    
    mean_abs_sorted_x_difference[iter] <- mean(
      abs(
        sort(sampled_x) -
          sort(ch12$abs_delta_meth)
      )
    )
  }
  
  
  tibble(
    feature = feature_i,
    contrast = contrast_i,
    iteration = seq_len(n_resample),
    match_status = "Matched",
    n_bins_used = strata$n_bins_used,
    n_autosome_available = n_auto,
    n_ch12 = n_ch12,
    observed_autosome_slope = observed_auto[["slope"]],
    observed_ch12_slope = observed_ch12[["slope"]],
    slope = slope,
    pearson_r = pearson_r,
    r_squared = r_squared,
    p_value = p_value,
    sampled_x_mean = sampled_x_mean,
    sampled_x_sd = sampled_x_sd,
    mean_abs_sorted_x_difference = mean_abs_sorted_x_difference
  )
}


set.seed(
  RANDOM_SEED + 1
)


downsample_n_x_iterations <- map_dfr(
  analysis_groups,
  run_matched_n_and_x,
  n_resample = N_RESAMPLE,
  max_bins = N_X_BINS
)


write_tsv(
  downsample_n_x_iterations,
  file.path(
    OUTDIR,
    "04_downsample_n-and-absDeltaMeth.iterations.tsv"
  )
)


downsample_n_x_summary <- downsample_n_x_iterations %>%
  group_by(
    feature,
    contrast
  ) %>%
  summarise(
    n_resamples = sum(!is.na(slope)),
    match_status = first(match_status),
    n_bins_used = first(n_bins_used),
    n_autosome_available = first(n_autosome_available),
    n_ch12 = first(n_ch12),
    observed_autosome_slope = first(observed_autosome_slope),
    observed_ch12_slope = first(observed_ch12_slope),
    mean_downsampled_autosome_slope = mean(slope, na.rm = TRUE),
    median_downsampled_autosome_slope = median(slope, na.rm = TRUE),
    slope_CI_2.5 = quantile(slope, 0.025, na.rm = TRUE),
    slope_CI_97.5 = quantile(slope, 0.975, na.rm = TRUE),
    proportion_slope_positive = mean(slope > 0, na.rm = TRUE),
    proportion_slope_greater_than_observed_Ch12 = mean(
      slope > first(observed_ch12_slope),
      na.rm = TRUE
    ),
    proportion_raw_p_lt_0.05 = mean(
      p_value < 0.05,
      na.rm = TRUE
    ),
    median_r_squared = median(
      r_squared,
      na.rm = TRUE
    ),
    median_mean_abs_sorted_x_difference = median(
      mean_abs_sorted_x_difference,
      na.rm = TRUE
    ),
    .groups = "drop"
  )


write_tsv(
  downsample_n_x_summary,
  file.path(
    OUTDIR,
    "04_downsample_n-and-absDeltaMeth.summary.tsv"
  )
)


# 14) Plot: observed chromosome-specific slopes ---------------------------------

slope_plot_data <- interaction_stats %>%
  select(
    feature,
    contrast,
    autosome_slope,
    autosome_slope_CI_low,
    autosome_slope_CI_high,
    ch12_slope,
    ch12_slope_CI_low,
    ch12_slope_CI_high
  ) %>%
  pivot_longer(
    cols = c(
      autosome_slope,
      ch12_slope
    ),
    names_to = "genomic_partition",
    values_to = "slope"
  ) %>%
  mutate(
    genomic_partition = recode(
      genomic_partition,
      autosome_slope = "Autosome",
      ch12_slope = "Chromosome_12"
    ),
    CI_low = if_else(
      genomic_partition == "Autosome",
      autosome_slope_CI_low,
      ch12_slope_CI_low
    ),
    CI_high = if_else(
      genomic_partition == "Autosome",
      autosome_slope_CI_high,
      ch12_slope_CI_high
    )
  )


p_slopes <- ggplot(
  slope_plot_data,
  aes(
    x = contrast,
    y = slope,
    shape = genomic_partition,
    group = genomic_partition
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +
  geom_errorbar(
    aes(
      ymin = CI_low,
      ymax = CI_high
    ),
    width = 0.15,
    position = position_dodge(
      width = 0.4
    )
  ) +
  geom_point(
    size = 2.5,
    position = position_dodge(
      width = 0.4
    )
  ) +
  facet_wrap(
    ~ feature,
    scales = "free_y"
  ) +
  labs(
    title = "Observed methylation-expression slopes: Autosome vs Chromosome 12",
    x = "Contrast",
    y = "Regression slope",
    shape = "Genomic partition"
  ) +
  theme_bw(
    base_size = 11
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    panel.grid.minor = element_blank()
  )


ggsave(
  file.path(
    OUTDIR,
    "01_observed_slopes.Autosome-vs-Ch12.pdf"
  ),
  plot = p_slopes,
  width = 12,
  height = 8
)


# 15) Plot: |Delta methylation| distributions -----------------------------------

for (feature_i in FEATURES) {
  plot_data <- analysis_complete %>%
    filter(
      feature == feature_i
    )
  
  
  p_x <- ggplot(
    plot_data,
    aes(
      x = abs_delta_meth,
      color = genomic_partition
    )
  ) +
    stat_ecdf(
      linewidth = 0.8
    ) +
    facet_wrap(
      ~ contrast,
      ncol = 3
    ) +
    labs(
      title = paste0(
        "|Delta methylation| distributions - ",
        feature_i
      ),
      x = "|Delta methylation|",
      y = "Empirical cumulative proportion",
      color = "Genomic partition"
    ) +
    theme_bw(
      base_size = 11
    ) +
    theme(
      panel.grid.minor = element_blank()
    )
  
  
  ggsave(
    file.path(
      OUTDIR,
      paste0(
        "02_absDeltaMeth_distribution.",
        feature_i,
        ".pdf"
      )
    ),
    plot = p_x,
    width = 11,
    height = 7.5
  )
}


# 16) Plot: matched-n autosomal slope distributions -----------------------------

reference_slopes_n <- downsample_n_summary %>%
  select(
    feature,
    contrast,
    observed_autosome_slope,
    observed_ch12_slope
  ) %>%
  pivot_longer(
    cols = c(
      observed_autosome_slope,
      observed_ch12_slope
    ),
    names_to = "reference",
    values_to = "slope"
  ) %>%
  mutate(
    reference = recode(
      reference,
      observed_autosome_slope = "Observed Autosome",
      observed_ch12_slope = "Observed Chromosome 12"
    )
  )


for (feature_i in FEATURES) {
  plot_data <- downsample_n_iterations %>%
    filter(
      feature == feature_i
    )
  
  reference_data <- reference_slopes_n %>%
    filter(
      feature == feature_i
    )
  
  
  p_down_n <- ggplot(
    plot_data,
    aes(
      x = slope
    )
  ) +
    geom_histogram(
      bins = 50,
      alpha = 0.8
    ) +
    geom_vline(
      data = reference_data,
      aes(
        xintercept = slope,
        linetype = reference
      ),
      linewidth = 0.8
    ) +
    facet_wrap(
      ~ contrast,
      ncol = 3,
      scales = "free_y"
    ) +
    labs(
      title = paste0(
        "Autosomal slopes after matching n to Chromosome 12 - ",
        feature_i
      ),
      x = "Downsampled autosomal regression slope",
      y = "Resampling count",
      linetype = "Reference"
    ) +
    theme_bw(
      base_size = 11
    ) +
    theme(
      panel.grid.minor = element_blank()
    )
  
  
  ggsave(
    file.path(
      OUTDIR,
      paste0(
        "03_downsample_n.slope_distribution.",
        feature_i,
        ".pdf"
      )
    ),
    plot = p_down_n,
    width = 11,
    height = 7.5
  )
}


# 17) Plot: matched-n + matched-|Delta methylation| slope distributions ----------

matched_plot_data <- downsample_n_x_iterations %>%
  filter(
    match_status == "Matched"
  )


reference_slopes_n_x <- downsample_n_x_summary %>%
  filter(
    match_status == "Matched"
  ) %>%
  select(
    feature,
    contrast,
    observed_autosome_slope,
    observed_ch12_slope
  ) %>%
  pivot_longer(
    cols = c(
      observed_autosome_slope,
      observed_ch12_slope
    ),
    names_to = "reference",
    values_to = "slope"
  ) %>%
  mutate(
    reference = recode(
      reference,
      observed_autosome_slope = "Observed Autosome",
      observed_ch12_slope = "Observed Chromosome 12"
    )
  )


for (feature_i in FEATURES) {
  plot_data <- matched_plot_data %>%
    filter(
      feature == feature_i
    )
  
  reference_data <- reference_slopes_n_x %>%
    filter(
      feature == feature_i
    )
  
  
  if (nrow(plot_data) == 0) {
    next
  }
  
  
  p_down_n_x <- ggplot(
    plot_data,
    aes(
      x = slope
    )
  ) +
    geom_histogram(
      bins = 50,
      alpha = 0.8
    ) +
    geom_vline(
      data = reference_data,
      aes(
        xintercept = slope,
        linetype = reference
      ),
      linewidth = 0.8
    ) +
    facet_wrap(
      ~ contrast,
      ncol = 3,
      scales = "free_y"
    ) +
    labs(
      title = paste0(
        "Autosomal slopes after matching n and |Delta methylation| - ",
        feature_i
      ),
      x = "Matched autosomal regression slope",
      y = "Resampling count",
      linetype = "Reference"
    ) +
    theme_bw(
      base_size = 11
    ) +
    theme(
      panel.grid.minor = element_blank()
    )
  
  
  ggsave(
    file.path(
      OUTDIR,
      paste0(
        "04_downsample_n-and-absDeltaMeth.slope_distribution.",
        feature_i,
        ".pdf"
      )
    ),
    plot = p_down_n_x,
    width = 11,
    height = 7.5
  )
}


# 18) Combined interpretation table ---------------------------------------------

x_distribution_wide <- x_distribution_summary %>%
  select(
    feature,
    contrast,
    genomic_partition,
    n,
    mean_abs_delta_meth,
    sd_abs_delta_meth,
    median_abs_delta_meth,
    min_abs_delta_meth,
    max_abs_delta_meth
  ) %>%
  pivot_wider(
    names_from = genomic_partition,
    values_from = c(
      n,
      mean_abs_delta_meth,
      sd_abs_delta_meth,
      median_abs_delta_meth,
      min_abs_delta_meth,
      max_abs_delta_meth
    )
  )


combined_summary <- interaction_stats %>%
  left_join(
    downsample_n_summary %>%
      select(
        feature,
        contrast,
        matched_n_resamples = n_resamples,
        matched_n_slope_median = median_downsampled_autosome_slope,
        matched_n_slope_CI_2.5 = slope_CI_2.5,
        matched_n_slope_CI_97.5 = slope_CI_97.5,
        matched_n_proportion_slope_positive = proportion_slope_positive,
        matched_n_proportion_slope_gt_Ch12 = proportion_slope_greater_than_observed_Ch12,
        matched_n_proportion_raw_p_lt_0.05 = proportion_raw_p_lt_0.05
      ),
    by = c(
      "feature",
      "contrast"
    )
  ) %>%
  left_join(
    downsample_n_x_summary %>%
      select(
        feature,
        contrast,
        matched_n_x_resamples = n_resamples,
        matched_n_x_status = match_status,
        matched_n_x_bins = n_bins_used,
        matched_n_x_slope_median = median_downsampled_autosome_slope,
        matched_n_x_slope_CI_2.5 = slope_CI_2.5,
        matched_n_x_slope_CI_97.5 = slope_CI_97.5,
        matched_n_x_proportion_slope_positive = proportion_slope_positive,
        matched_n_x_proportion_slope_gt_Ch12 = proportion_slope_greater_than_observed_Ch12,
        matched_n_x_proportion_raw_p_lt_0.05 = proportion_raw_p_lt_0.05,
        matched_n_x_median_distribution_difference = median_mean_abs_sorted_x_difference
      ),
    by = c(
      "feature",
      "contrast"
    )
  ) %>%
  left_join(
    x_distribution_tests,
    by = c(
      "feature",
      "contrast"
    )
  ) %>%
  left_join(
    x_distribution_wide,
    by = c(
      "feature",
      "contrast"
    )
  )


write_tsv(
  combined_summary,
  file.path(
    OUTDIR,
    "05_Autosome-vs-Ch12.combined_summary.tsv"
  )
)


# 19) Print key results ----------------------------------------------------------

message("")
message("Primary chromosome interaction results:")
print(
  interaction_stats %>%
    arrange(
      feature,
      contrast
    )
)


message("")
message("Matched-n resampling summary:")
print(
  downsample_n_summary %>%
    arrange(
      feature,
      contrast
    )
)


message("")
message("Matched-n + |Delta methylation| resampling summary:")
print(
  downsample_n_x_summary %>%
    arrange(
      feature,
      contrast
    )
)


message("")
message("Analysis completed successfully.")
message("Outputs written to: ", OUTDIR)

