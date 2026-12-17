#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Cepo)
  library(zellkonverter)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
})

args <- commandArgs(trailingOnly = TRUE)

input_h5ad      <- NULL
cell_type_col   <- NULL
output_rds      <- NULL
output_stats    <- NULL
output_pvalues  <- NULL
compute_pvalue  <- 100
prefilter_pzero <- 0.4

for (i in seq_along(args)) {
  if (args[i] == "--input_h5ad")      input_h5ad      <- args[i + 1]
  if (args[i] == "--cell_type_col")   cell_type_col   <- args[i + 1]
  if (args[i] == "--output_rds")      output_rds      <- args[i + 1]
  if (args[i] == "--output_stats")    output_stats    <- args[i + 1]
  if (args[i] == "--output_pvalues")  output_pvalues  <- args[i + 1]
  if (args[i] == "--compute_pvalue")  compute_pvalue  <- as.integer(args[i + 1])
  if (args[i] == "--prefilter_pzero") {
    # "none" matches Cepo()'s own package default (prefilter_pzero = NULL, prefiltering
    # skipped entirely) -- used when the input expression matrix is already QC'd upstream.
    prefilter_pzero <- if (args[i + 1] == "none") NULL else as.numeric(args[i + 1])
  }
}

cat("Input h5ad      :", input_h5ad, "\n")
cat("Cell type column:", cell_type_col, "\n")
cat("computePvalue   :", compute_pvalue, "\n")
cat("prefilter_pzero :", prefilter_pzero, "\n")

sce <- readH5AD(input_h5ad, reader = "R")
cat("Loaded", ncol(sce), "cells x", nrow(sce), "genes\n")

if (!cell_type_col %in% colnames(colData(sce))) {
  stop("Cell type column '", cell_type_col, "' not found. Available: ",
       paste(colnames(colData(sce)), collapse = ", "))
}

assay_name <- if ("X" %in% assayNames(sce)) "X" else assayNames(sce)[1]
cat("Using assay:", assay_name, "\n")

exprs_mat <- as.matrix(assay(sce, assay_name))
cell_types <- as.character(colData(sce)[[cell_type_col]])

cat("Cell type distribution:\n")
ct_counts <- table(cell_types)
print(ct_counts)

# Cepo drops (NA-fills) any cell type with fewer than minCells (= 20, Cepo's default) cells, and a
# single all-NA column turns every cell type's statistic into NA. Fail early with a clear message.
CEPO_MIN_CELLS <- 20
too_small <- ct_counts[ct_counts < CEPO_MIN_CELLS]
if (length(too_small) > 0) {
  stop("Cepo needs >= ", CEPO_MIN_CELLS, " cells per cell type; too small: ",
       paste(sprintf("%s (%d)", names(too_small), as.integer(too_small)), collapse = ", "),
       ". Raise --min_cells_per_celltype or merge these cell types upstream.")
}

# Cepo's fast p-values bootstrap the cell labels *with replacement*. A cell type with only a few
# dozen cells regularly falls below minCells in some bootstrap, and one such bootstrap makes every
# p-value (for every cell type) NA. Below ~50 cells this is likely with 100 bootstraps.
CEPO_PVAL_SAFE_CELLS <- 50
if (!is.null(compute_pvalue) && compute_pvalue > 0) {
  marginal <- ct_counts[ct_counts < CEPO_PVAL_SAFE_CELLS]
  if (length(marginal) > 0) {
    cat("WARNING: cell types with <", CEPO_PVAL_SAFE_CELLS, "cells:",
        paste(sprintf("%s (%d)", names(marginal), as.integer(marginal)), collapse = ", "), "\n",
        "WARNING: Cepo's bootstrap p-values will likely be NA for ALL cell types.\n",
        "WARNING: Cepo stats (cepo_norm) are unaffected; the cepo_s variant needs the p-values.\n")
  }
}

# Cepo wraps its results in S4Vectors::DataFrame(), whose check.names=TRUE rewrites non-syntactic
# names (e.g. "IN-CGE" -> "IN.CGE", "5HT" -> "X5HT"); its own bootstrap then indexes by the
# original name and crashes ("subscript contains invalid names"). Run Cepo on syntactic
# placeholders and map back afterwards. Placeholders are zero-padded and assigned in sorted label
# order, so Cepo sees the cell types in the same order as before (identical RNG use / results).
orig_labels <- sort(unique(cell_types))
placeholders <- sprintf("ct%03d", seq_along(orig_labels))
cat("Cell type placeholder mapping (Cepo is run on placeholders):\n")
print(data.frame(placeholder = placeholders, cell_type = orig_labels), row.names = FALSE)

restore_labels <- function(x) {
  restored <- orig_labels[match(x, placeholders)]
  if (anyNA(restored)) {
    stop("Could not map Cepo output columns back to cell type labels: ",
         paste(x[is.na(restored)], collapse = ", "))
  }
  restored
}

set.seed(602)

cepo_results <- Cepo(
  exprsMat        = exprs_mat,
  cellTypes       = placeholders[match(cell_types, orig_labels)],
  computePvalue   = compute_pvalue,
  prefilter_pzero = prefilter_pzero
)

colnames(cepo_results$stats) <- restore_labels(colnames(cepo_results$stats))
if (!is.null(cepo_results$pvalues)) {
  colnames(cepo_results$pvalues) <- restore_labels(colnames(cepo_results$pvalues))
}
if (!is.null(cepo_results$geneStatistics)) {
  names(cepo_results$geneStatistics) <- restore_labels(names(cepo_results$geneStatistics))
}

if (!is.null(cepo_results$pvalues) && all(is.na(as.matrix(cepo_results$pvalues)))) {
  cat("WARNING: all Cepo p-values are NA (a bootstrap resample dropped a small cell type below",
      CEPO_MIN_CELLS, "cells).\n",
      "WARNING: cepo_norm is still valid; cepo_s will fail. Merge/drop small cell types or raise",
      "--min_cells_per_celltype to ~", CEPO_PVAL_SAFE_CELLS, ".\n")
}

saveRDS(cepo_results, file = output_rds)

write_matrix <- function(mat, path) {
  # Go via a base matrix and check.names = FALSE: as.data.frame() on a DataFrame applies
  # make.names() by default, which would mangle labels like "IN-CGE" in the CSV header.
  m <- as.matrix(mat)
  df <- data.frame(gene = rownames(m), m, check.names = FALSE, stringsAsFactors = FALSE)
  rownames(df) <- NULL
  write.table(df, path, sep = ",", row.names = FALSE, col.names = TRUE, quote = FALSE)
  cat("Wrote", path, ":", nrow(df), "genes x", ncol(df) - 1, "cell types\n")
}

write_matrix(cepo_results$stats, output_stats)

if (is.null(cepo_results$pvalues)) {
  stop("Cepo returned no p-value matrix; computePvalue must be > 0 for the cepo_s variant.")
}
write_matrix(cepo_results$pvalues, output_pvalues)

cat("Cepo complete.\n")
