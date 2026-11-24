#!/usr/bin/env Rscript
# DATE: 20261122
# AUTHOR: MZF
# SCRIPT: 02_02_UpsetPlotCompoundShuffled_01_databases_V02.R
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL: Build VMR x contrast membership tables for one six-contrast shuffled set.
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# USAGE: Rscript 02_02_UpsetPlotCompoundShuffled_01_databases_V02.R DATASET data_directory
#   e.g. DATASET = pseudomorphs_01_02_03
# REQUIRED PACKAGE: data.table
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript 02_02_UpsetPlotCompoundShuffled_01_databases_V02.R pseudomorphs_01_02_03 data_directory")
}
dataset <- args[1]
data_dir <- args[2]

# Extract exactly three consecutive pseudomorph IDs and check set boundaries.
match <- regmatches(dataset, regexec("^pseudomorphs_([0-9]{2})_([0-9]{2})_([0-9]{2})$", dataset))[[1]]
if (length(match) != 4L) stop("Invalid dataset: ", dataset)
nums <- as.integer(match[-1])
if (anyNA(nums) || nums[1] < 1L || nums[3] > 27L ||
    (nums[1] - 1L) %% 3L != 0L || !identical(nums, nums[1] + 0:2)) {
  stop("Dataset must be one of the nine consecutive pseudomorph triples: ", dataset)
}
ids <- sprintf("sM_%02d", nums)
sex_ctrl <- paste0("f_vs_", ids)
morph_ctrl <- c(paste0(ids[1], "_vs_", ids[2]),
                paste0(ids[1], "_vs_", ids[3]),
                paste0(ids[2], "_vs_", ids[3]))
contrast_cols <- c(sex_ctrl, morph_ctrl)

prefix <- file.path(data_dir, paste0("vmr_", dataset, ".contrastSharing"))
vmr_file <- file.path(data_dir, paste0("vmr_", dataset, ".bed"))
dmr_file <- file.path(data_dir, paste0("dmr_", dataset, ".withIDs.tsv"))
if (!file.exists(vmr_file)) stop("VMR BED not found: ", vmr_file)
if (!file.exists(dmr_file)) stop("DMR table not found: ", dmr_file)
dir.create(dirname(prefix), showWarnings = FALSE, recursive = TRUE)
out_long <- paste0(prefix, ".long.tsv")
out_binary <- paste0(prefix, ".binary.tsv")
out_counts <- paste0(prefix, ".contrastCounts.tsv")

expected_map <- data.table(
  condition = c(rep("shuffled_sex", 3L), rep("shuffled_morph", 3L)),
  comparison = contrast_cols
)
meta_cols <- c("chr", "start", "end", "cons_id", "dmr_ids", "chromosome_type")

# (A) Read and validate the two outputs of 06_01.
vmr <- fread(vmr_file, header = FALSE)
if (ncol(vmr) != 5L) {
  stop("VMR BED must contain exactly five columns: chr, start, end, vmr_id, collapsed_dmr_ids")
}
setnames(vmr, c("chr", "start", "end", "cons_id", "dmr_ids"))
vmr[, `:=`(chr = as.character(chr), start = as.integer(start),
           end = as.integer(end), cons_id = as.character(cons_id),
           dmr_ids = as.character(dmr_ids))]
if (anyNA(vmr[, .(chr, start, end, cons_id, dmr_ids)]) ||
    any(vmr$start >= vmr$end) || anyDuplicated(vmr$cons_id)) {
  stop("Invalid VMR coordinates, missing VMR metadata, or duplicated VMR IDs")
}

dmr <- fread(dmr_file)
required <- c("dmr_id", "condition", "comparison")
missing_cols <- setdiff(required, names(dmr))
if (length(missing_cols)) stop("Missing required DMR columns: ", paste(missing_cols, collapse = ", "))
if (anyNA(dmr[, ..required]) || anyDuplicated(dmr$dmr_id)) {
  stop("Missing condition/comparison/DMR IDs or duplicated DMR IDs")
}
observed_map <- unique(dmr[, .(condition, comparison)])
missing_pairs <- fsetdiff(expected_map, observed_map)
unexpected_pairs <- fsetdiff(observed_map, expected_map)
if (nrow(missing_pairs) || nrow(unexpected_pairs)) {
  if (nrow(missing_pairs)) { cat("Missing condition/contrast pairs:\n"); print(missing_pairs) }
  if (nrow(unexpected_pairs)) { cat("Unexpected condition/contrast pairs:\n"); print(unexpected_pairs) }
  stop("Input must contain exactly the six condition/contrast pairs for ", dataset)
}

# (B) Expand contributing source DMR IDs from each compound VMR.
if (any(!nzchar(vmr$dmr_ids))) stop("One or more VMRs have empty DMR ID lists")
vmr_map <- vmr[, .(dmr_id = unlist(strsplit(dmr_ids, ",", fixed = TRUE), use.names = FALSE)),
               by = .(chr, start, end, cons_id, dmr_ids)]
if (anyNA(vmr_map$dmr_id) || any(!nzchar(vmr_map$dmr_id))) {
  stop("Empty DMR identifier in a collapsed VMR")
}
if (anyDuplicated(vmr_map[, .(cons_id, dmr_id)])) {
  stop("A DMR identifier occurs more than once within a VMR")
}
if (nrow(vmr_map) != nrow(dmr) || !setequal(vmr_map$dmr_id, dmr$dmr_id)) {
  stop("DMR IDs in VMR BED do not match exactly the DMR substrate table")
}

# (C) Associate every constituent DMR with its source contrast.
joined <- merge(vmr_map, dmr[, .(dmr_id, condition, comparison)],
                by = "dmr_id", all.x = TRUE, sort = FALSE)
if (anyNA(joined$comparison)) stop("Some VMR DMR IDs could not be mapped to contrasts")
joined[, chromosome_type := fifelse(chr == "Parae_12", "Sex_Ch", "Autosome")]
contrast_long <- unique(joined[, .(chr, start, end, cons_id, dmr_ids,
                                   chromosome_type, dmr_id, condition, comparison)])
setorder(contrast_long, chr, start, end, comparison, dmr_id)

# (D) Construct six ordered binary membership columns, one row per VMR.
binary_long <- unique(contrast_long[, .(chr, start, end, cons_id, dmr_ids,
                                        chromosome_type, contrast = comparison, present = 1L)])
wide <- dcast(binary_long,
              chr + start + end + cons_id + dmr_ids + chromosome_type ~ contrast,
              value.var = "present", fill = 0L)
missing_binary <- setdiff(contrast_cols, names(wide))
if (length(missing_binary)) stop("Expected contrast columns missing: ", paste(missing_binary, collapse = ", "))
if (nrow(wide) != nrow(vmr) || anyDuplicated(wide$cons_id)) {
  stop("Binary table must contain exactly one row per VMR")
}
setcolorder(wide, c(meta_cols, contrast_cols))
wide[, n_contrasts := rowSums(.SD), .SDcols = contrast_cols]
wide[, contrast_list := apply(.SD, 1L, function(x) paste(contrast_cols[as.integer(x) == 1L], collapse = ",")),
     .SDcols = contrast_cols]
wide[, contrast_combo := apply(.SD, 1L, function(x) paste(contrast_cols[as.integer(x) == 1L], collapse = "&")),
     .SDcols = contrast_cols]
if (any(wide$n_contrasts < 1L)) stop("Every VMR must have at least one contrast")
setcolorder(wide, c(meta_cols, "n_contrasts", "contrast_list", "contrast_combo", contrast_cols))
setorder(wide, chr, start, end)

# (E) Per-contrast VMR counts for compatibility with existing scripts.
contrast_counts <- data.table(
  contrast = contrast_cols,
  n_consensus_dmrs = vapply(contrast_cols, function(cc) sum(wide[[cc]] == 1L), integer(1L))
)

# (F) QC and export.
cat("=== Compound shuffled VMR contrast membership ===\n")
cat("Dataset: ", dataset, "\n", sep = "")
cat("DMRs: ", nrow(dmr), " | VMRs: ", nrow(vmr),
    " | VMR-DMR pairs: ", nrow(vmr_map), "\n", sep = "")
cat("\nDMRs per source condition/contrast:\n")
print(dmr[, .N, by = .(condition, comparison)][order(condition, comparison)])
cat("\nVMRs by number of contrasts:\n")
print(wide[, .N, by = n_contrasts][order(n_contrasts)])
cat("\nVMRs by chromosome partition:\n")
print(wide[, .N, by = chromosome_type])
cat("\nVMRs per contrast:\n")
print(contrast_counts)
fwrite(contrast_long, out_long, sep = "\t", quote = FALSE, na = "NA")
fwrite(wide, out_binary, sep = "\t", quote = FALSE, na = "NA")
fwrite(contrast_counts, out_counts, sep = "\t", quote = FALSE, na = "NA")
cat("\nWrote:\n  ", paste(c(out_long, out_binary, out_counts), collapse = "\n  "), "\n", sep = "")
