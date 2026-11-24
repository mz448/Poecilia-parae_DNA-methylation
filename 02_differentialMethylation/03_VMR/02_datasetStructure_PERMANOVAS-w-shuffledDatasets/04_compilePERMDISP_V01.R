#!/usr/bin/env Rscript
# DATE:   2026-11-23
# AUTHOR: MZF
# SCRIPT: 04_compilePERMDISP_V01.R
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL: Compile PERMDISP tests for biological sex and male morph from one
#       real plus nine balanced-shuffled VMR datasets; compare the real F
#       statistic with descriptive mean/SD of shuffled F statistics.
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# USAGE:
#   Rscript 04_compilePERMDISP_V01.R dmr_sets.tsv vmr_methylation [output_dir]
# NOTE: Reads existing PERMDISP outputs. Does NOT remap methylation or rerun tests.
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (!(length(args) %in% c(2L, 3L))) {
  stop('Usage: Rscript 04_compilePERMDISP_V01.R dmr_sets.tsv results_root [output_dir]')
}
sets_file <- args[1L]
root <- args[2L]
out <- if (length(args) == 3L) args[3L] else root
if (!file.exists(sets_file)) stop('Missing set definition file: ', sets_file)
if (!dir.exists(root)) stop('Missing results root: ', root)

mapping <- fread(sets_file)
required_map <- c('condition', 'contrast', 'set')
if (length(setdiff(required_map, names(mapping)))) {
  stop('dmr_sets.tsv must have columns: ', paste(required_map, collapse=', '))
}
if (anyNA(mapping[, ..required_map])) stop('Missing values in dmr_sets.tsv')
sets <- unique(mapping$set)
if (!('real' %in% sets) || length(sets) != 10L || any(table(mapping$set) != 6L)) {
  stop('Expected one real and nine shuffled sets, each with six contrasts')
}
sets <- c('real', sort(setdiff(sets, 'real')))
if (!all(grepl('^pseudomorphs_[0-9]{2}_[0-9]{2}_[0-9]{2}$', sets[-1L]))) {
  stop('Unexpected shuffled set IDs in dmr_sets.tsv')
}
models <- c('sex', 'male_morph')

read_test <- function(dataset, model) {
  file <- file.path(root, dataset, 'permanova',
                    paste0('PERMDISP.', model, '.results.', dataset, '.tsv'))
  if (!file.exists(file)) stop('Missing PERMDISP result: ', file)
  x <- fread(file, check.names = FALSE)
  if (!all(c('dataset','model','term') %in% names(x))) {
    stop('PERMDISP output lacks dataset/model/term columns: ', file)
  }
  if (any(x$dataset != dataset) || any(x$model != model)) {
    stop('Dataset/model identity mismatch in ', file)
  }
  # vegan::permutest.betadisper() contains group-effect and residual rows.
  # The test statistics belong to the group-effect row only.
  group_rows <- which(grepl(paste0('^(Groups?|group|', model, ')$'), trimws(x$term), ignore.case=TRUE))
  if (length(group_rows) != 1L) {
    group_rows <- which(!grepl('Residual|Total', x$term, ignore.case=TRUE))
  }
  if (length(group_rows) != 1L) {
    stop('Could not identify the unique group-effect row in ', file,
         '. Found terms: ', paste(x$term, collapse=', '))
  }
  row <- x[group_rows]
  f_col <- intersect(c('F', 'F.Model', 'F.value', 'F_value'), names(row))
  p_col <- intersect(c('Pr(>F)', 'Pr(>F).', 'p.value', 'p_value'), names(row))
  if (length(f_col) == 0L || length(p_col) == 0L) {
    stop('Missing F or Pr(>F) column in ', file,
         '. Columns: ', paste(names(row), collapse=', '))
  }
  f_stat <- suppressWarnings(as.numeric(row[[f_col[1L]]]))
  p_val <- suppressWarnings(as.numeric(row[[p_col[1L]]]))
  if (length(f_stat) != 1L || !is.finite(f_stat) ||
      length(p_val) != 1L || !is.finite(p_val) || p_val < 0 || p_val > 1) {
    stop('Invalid PERMDISP F statistic or p-value in ', file)
  }
  df_col <- intersect(c('Df','df'), names(row))
  nperm_col <- intersect(c('N.Perm','N_Perm','n_permutations'), names(row))
  data.table(dataset=dataset,
             dataset_type=if (dataset == 'real') 'real' else 'balanced_shuffled',
             model=model,
             n_vmrs_complete=if ('n_vmrs_complete' %in% names(row))
               as.integer(row$n_vmrs_complete) else NA_integer_,
             df=if (length(df_col)) as.numeric(row[[df_col[1L]]]) else NA_real_,
             F_statistic=f_stat,
             p_value=p_val,
             n_permutations=if (length(nperm_col))
               as.integer(row[[nperm_col[1L]]]) else NA_integer_)
}

all <- rbindlist(lapply(sets, function(s) {
  rbindlist(lapply(models, function(model) read_test(s, model)))
}))
if (nrow(all) != 20L || anyDuplicated(all, by=c('dataset','model'))) {
  stop('Expected exactly 20 unique dataset/model PERMDISP results')
}

shuffled <- all[dataset_type == 'balanced_shuffled', .(
  n_datasets=.N,
  Mean_F=mean(F_statistic), SD_F=sd(F_statistic),
  Min_F=min(F_statistic), Max_F=max(F_statistic),
  Mean_n_vmrs_complete=mean(n_vmrs_complete, na.rm=TRUE)
), by=model]
if (any(shuffled$n_datasets != 9L)) stop('Each model must have nine shuffled observations')
real <- all[dataset == 'real', .(model, Real_F=F_statistic,
                                 Real_p_value=p_value,
                                 Real_n_vmrs_complete=n_vmrs_complete)]
summary <- merge(real, shuffled, by='model', sort=FALSE)
summary[, `:=`(
  F_difference=Real_F-Mean_F,
  F_standardized_difference=ifelse(SD_F > 0, (Real_F-Mean_F)/SD_F, NA_real_),
  F_real_to_shuffled_ratio=ifelse(Mean_F > 0, Real_F/Mean_F, NA_real_),
  Shuffled_lower_1SD_F=pmax(0, Mean_F-SD_F),
  Shuffled_upper_1SD_F=Mean_F+SD_F
)]
summary[, model_order := match(model, models)]
setorder(summary, model_order)
summary[, model_order := NULL]

# Keep group-level distances separately for optional descriptive summaries.
read_group_distances <- function(dataset, model) {
  file <- file.path(root, dataset, 'permanova',
                    paste0('PERMDISP.', model, '.group_distances.', dataset, '.tsv'))
  if (!file.exists(file)) stop('Missing PERMDISP group distances: ', file)
  x <- fread(file)
  needed <- c('dataset','model','group','mean_distance_to_median')
  if (length(setdiff(needed, names(x)))) stop('Bad group distance file: ', file)
  if (any(x$dataset != dataset) || any(x$model != model)) stop('Wrong identifiers: ', file)
  if (anyDuplicated(x, by=c('dataset','model','group'))) stop('Duplicate group: ', file)
  # x[, dataset_type := if (dataset == 'real') 'real' else 'balanced_shuffled']
  x[, dataset_type := fifelse(dataset == "real", "real", "balanced_shuffled")]
  x
}
group_all <- rbindlist(lapply(sets, function(s) {
  rbindlist(lapply(models, function(model) read_group_distances(s, model)))
}), use.names=TRUE, fill=TRUE)

# Group-specific distances retain ORIGINAL biological labels in all datasets.
group_ref <- group_all[dataset_type == 'balanced_shuffled', .(
  n_datasets=.N,
  Mean_distance=mean(mean_distance_to_median),
  SD_distance=sd(mean_distance_to_median),
  Min_distance=min(mean_distance_to_median),
  Max_distance=max(mean_distance_to_median)
), by=.(model,group)]
if (any(group_ref$n_datasets != 9L)) stop('Group distance summary should have nine datasets per group')
group_real <- group_all[dataset_type == 'real', .(
  model,group,Real_distance=mean_distance_to_median
)]
group_summary <- merge(group_real,group_ref, by=c('model','group'))
group_summary[, `:=`(
  distance_difference=Real_distance-Mean_distance,
  distance_standardized_difference=ifelse(SD_distance>0,
                                          (Real_distance-Mean_distance)/SD_distance,NA_real_)
)]

# For each dataset, the group means measure spread within each biological group.
# They are not a substitute for the PERMDISP F test.
dir.create(out, recursive=TRUE, showWarnings=FALSE)
outputs <- list(
  'PERMDISP.all10Datasets.tsv'=all,
  'PERMDISP.realVsShuffled.globalSummary.tsv'=summary,
  'PERMDISP.groupDistances.all10Datasets.tsv'=group_all,
  'PERMDISP.groupDistances.realVsShuffled.globalSummary.tsv'=group_summary
)
for (name in names(outputs)) {
  path <- file.path(out, name)
  fwrite(outputs[[name]], path, sep='\t', quote=FALSE, na='NA')
  cat('Wrote ', path, ' (', nrow(outputs[[name]]), ' rows)\n', sep='')
}
print(summary[, .(model,Real_F,Real_p_value,Mean_F,SD_F,F_standardized_difference)])
