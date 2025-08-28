## Capture the output and error logs
output_log <- file(snakemake@log[["stdout"]], open="wt")
error_log <- file(snakemake@log[["stderr"]], open="wt")
sink(output_log, type = "output")
sink(error_log, type = "message")

# Load required libraries
suppressPackageStartupMessages({
  library(nebula)
  library(Seurat)
  library(dplyr)
  library(Matrix)
  library(data.table)
  library(qs)
})

# Get parameters from Snakemake
seurat_file <- snakemake@input$seurat_obj
results_file <- snakemake@output$results
summary_file <- snakemake@output$summary

target_variable <- snakemake@params$target_variable
comparison <- snakemake@params$comparison
covariates <- snakemake@params$covariates
model <- snakemake@params$model
method <- snakemake@params$method
baseline_level <- snakemake@params$baseline_level
cell_type <- snakemake@params$cell_type
batch_number <- snakemake@params$batch_number
total_batches <- snakemake@params$total_batches
custom_gene_list <- snakemake@params$custom_gene_list
include_offset <- snakemake@params$include_offset
offset_column <- snakemake@config$nebula_params$offset_column
id_column <- snakemake@params$id_column

# Handle optional parameters
has_baseline <- !is.null(baseline_level) && baseline_level != ""
use_custom_genes <- !is.null(custom_gene_list) && custom_gene_list != ""

# Load configuration for NEBULA parameters
config <- snakemake@config
nebula_params <- config$nebula_params

cat("=== NEBULA Batch Processing ===\n")
cat("Cell type:", cell_type, "\n")
cat("Comparison:", comparison, "\n")
cat("Batch:", batch_number, "of", total_batches, "\n")
cat("Target variable:", target_variable, "\n")
cat("Include offset:", include_offset, "\n")
cat("Custom gene list:", ifelse(use_custom_genes, custom_gene_list, "None"), "\n")

# Load Seurat object
cat("Loading Seurat object...\n")
if(grepl("\\.qs$", seurat_file, ignore.case = TRUE)) {
  library(qs)
  seurat_obj <- qread(seurat_file)
  seurat_obj <- UpdateSeuratObject(seurat_obj)
  cat("Loaded .qs file\n")
} else {
  seurat_obj <- readRDS(seurat_file)
  seurat_obj <- UpdateSeuratObject(seurat_obj)
  cat("Loaded .rds file\n")
}

# Parse comparison to get the two levels being compared
comparison_levels <- strsplit(comparison, "_")[[1]]
level1 <- comparison_levels[1]
level2 <- comparison_levels[2]

cat("Comparing:", level1, "vs", level2, "\n")

# Filter cells for the specific comparison
cat("Filtering cells for comparison...\n")
cells_to_keep <- seurat_obj@meta.data[[target_variable]] %in% c(level1, level2)
seurat_filtered <- subset(seurat_obj, cells = colnames(seurat_obj)[cells_to_keep])

cat("Number of cells after filtering:", ncol(seurat_filtered), "\n")

# Prepare metadata with proper factor levels
metadata <- seurat_filtered@meta.data

# Set factor levels for comparison - order matters for NEBULA interpretation
if(has_baseline && (level2 == baseline_level || level1 == baseline_level)) {
  if(level2 == baseline_level) {
    metadata$comparison_group <- factor(metadata[[target_variable]], levels = c(level2, level1))
  } else {
    metadata$comparison_group <- factor(metadata[[target_variable]], levels = c(level1, level2))
  }
} else {
  reference_level <- sort(c(level1, level2))[1]
  contrast_level <- sort(c(level1, level2))[2]  
  metadata$comparison_group <- factor(metadata[[target_variable]], levels = c(reference_level, contrast_level))
  cat("No baseline relationship - using alphabetical order: reference =", reference_level, ", contrast =", contrast_level, "\n")
}

# Case
LEVEL <- levels(metadata$comparison_group)[2]

# Check group counts
group_counts <- table(metadata$comparison_group)
cat("Group counts:\n")
print(group_counts)

if(any(group_counts < 10)) {
  stop("Not enough cells in one or both groups (minimum 10 required)")
}

# Prepare count matrix
count_matrix <- GetAssayData(seurat_filtered, assay = "RNA", slot = "counts")

cat("Removing temporary seurat objects to free memory...\n")
rm(seurat_obj, seurat_filtered)
gc()

# Load custom gene list if provided
if(use_custom_genes) {
  cat("Loading custom gene list from:", custom_gene_list, "\n")
  
  if(grepl("\\.csv$", custom_gene_list, ignore.case = TRUE)) {
    # CSV format
    gene_list_df <- read.csv(custom_gene_list, stringsAsFactors = FALSE)
    if(ncol(gene_list_df) == 1) {
      custom_genes <- gene_list_df[, 1]
    } else {
      # If multiple columns, take the first one
      custom_genes <- gene_list_df[, 1]
      cat("Multiple columns detected, using first column\n")
    }
  } else {
    # TXT format - assume one gene per line
    custom_genes <- readLines(custom_gene_list)
  }
  
  # Remove empty lines and trim whitespace
  custom_genes <- trimws(custom_genes[custom_genes != ""])
  
  # Filter to genes present in the count matrix
  genes_in_matrix <- intersect(custom_genes, rownames(count_matrix))
  genes_missing <- setdiff(custom_genes, rownames(count_matrix))
  
  cat("Custom genes requested:", length(custom_genes), "\n")
  cat("Custom genes found in matrix:", length(genes_in_matrix), "\n")
  cat("Custom genes missing:", length(genes_missing), "\n")
  
  if(length(genes_missing) > 0) {
    cat("Missing genes (first 10):", paste(head(genes_missing, 10), collapse = ", "), "\n")
  }
  
  if(length(genes_in_matrix) == 0) {
    stop("No custom genes found in the count matrix!")
  }
  
  # Use only custom genes
  genes_to_test <- genes_in_matrix
  
} else {
  # Use all genes, apply filtering
  cat("Using all genes with filtering...\n")
  gene_counts <- rowSums(count_matrix > nebula_params$min_expression)
  genes_to_keep <- gene_counts >= nebula_params$min_cells
  
  cat("Total genes before filtering:", nrow(count_matrix), "\n")
  cat("Genes after filtering:", sum(genes_to_keep), "\n")
  
  genes_to_test <- rownames(count_matrix)[genes_to_keep] ### TODO: Check if this is correct
}

# Split genes into batches
if(total_batches > 1) {
  cat("Splitting", length(genes_to_test), "genes into", total_batches, "batches\n")
  
  # Create roughly equal batches
  genes_per_batch <- ceiling(length(genes_to_test) / total_batches)
  start_idx <- (batch_number - 1) * genes_per_batch + 1
  end_idx <- min(batch_number * genes_per_batch, length(genes_to_test))
  
  batch_genes <- genes_to_test[start_idx:end_idx]
  
  cat("Batch", batch_number, "testing genes", start_idx, "to", end_idx, "(", length(batch_genes), "genes )\n")
} else {
  batch_genes <- genes_to_test
  cat("Single batch mode - testing", length(batch_genes), "genes\n")
}

if(length(batch_genes) == 0) {
  cat("No genes to test in this batch - creating empty results\n")
  
  # Create empty results
  meta_cols <- data.frame(
    gene           = batch_genes,
    stringsAsFactors = FALSE
  )

  dyn_cols <- lapply(LEVEL, function(lv) {
    data.frame(
      !!paste0("logFC_comparison_group", lv)      := NA_real_,
      !!paste0("p_comparison_group", lv)          := NA_real_,
      !!paste0("q_comparison_group", lv)          := NA_real_,
      !!paste0("log2FC_comparison_group", lv)     := NA_real_,
      !!paste0("abs_log2FC_comparison_group", lv) := NA_real_,
      !!paste0("neg_log10_pval_", lv)             := NA_real_
    )
  })

  empty_results <- cbind(meta_cols, do.call(cbind, dyn_cols))
  
  write.csv(empty_results, results_file, row.names = FALSE, quote = FALSE)
  writeLines("Empty batch - no genes to test", summary_file)
  cat("Empty results saved\n")
  quit(save = "no", status = 0)
}

# Filter count matrix to batch genes
count_matrix_batch <- count_matrix[ which(rownames(count_matrix) %in% batch_genes), ]

# Prepare design formula
available_covariates <- covariates[covariates %in% colnames(metadata)]
if(length(available_covariates) > 0) {
  formula_str <- as.formula(paste("~ comparison_group +", paste(available_covariates, collapse = " + ")))
} else {
  formula_str <- as.formula("~ comparison_group")
}

cat("Model formula:", paste(as.character(formula_str), collapse = " "), "\n")

# Create predictor matrix
pred_matrix <- metadata[, c("comparison_group", available_covariates), drop = FALSE]
mm <- model.matrix(formula_str, data = pred_matrix)

# Prepare data for NEBULA
cat("Preparing data for NEBULA...\n")
#data_mat <- as.matrix(t(count_matrix_batch))

# Group cells and prepare NEBULA input
data_summary <- group_cell(
  count = count_matrix_batch,
  id = metadata[[id_column]],
  pred = mm
)
# Group cell returns NULL if data is already grouped
if(is.null(data_summary)) {
  data_summary <- list(
    count = count_matrix_batch,
    id = metadata[[id_column]],
    pred = mm
  )
}

# Handle offset
if(include_offset) {
  cat("Including offset (library size) in model\n")
  if(!(offset_column %in% colnames(metadata))) {
    stop(paste("Offset column", offset_column, "not found in metadata"))
  }
  offset_values <- metadata[[offset_column]]
} else {
  cat("Not including offset in model\n")
  offset_values <- NULL
}

# Run NEBULA-HL
cat("Running NEBULA-HL analysis on", nrow(count_matrix_batch), "genes...\n")
tryCatch({
  re <- nebula(
    data_summary$count,
    data_summary$id,
    pred = data_summary$pred,
    offset = offset_values,
    model = model,
    method = method,
    verbose = TRUE
  )
  
  # Extract results
  results <- re$summary

  # easy fix for a column name issue. Not ideal but works for now
  cn <- colnames(results)
  cn <- gsub(LEVEL, paste0("_", LEVEL), cn)
  colnames(results) <- cn
    
  # Add additional statistics
  # Nebula actually gives logFC as log(e) fold change, convert to log2FC
  # Choose the level you want (or derive from your metadata)
  results <- results %>%
    mutate(
      across(
        starts_with("logFC"),
        ~ log2(exp(.x)),
        .names = "log2FC_{.col}"
      )
    ) %>%
    rename_with(~ gsub("^log2FC_logFC_", "log2FC_", .x),
                starts_with("log2FC_logFC_")) %>%
    mutate(
      across(
        starts_with("p_"),
        ~ -log10(pmax(.x, .Machine$double.xmin)),
        .names = "neg_log10_{.col}"
      )
    ) %>%
    mutate(
      !!paste0("abs_log2FC_comparison_group_", LEVEL) :=
        abs(.data[[paste0("log2FC_comparison_group_", LEVEL)]])
    ) %>%
    select(-starts_with("logFC"), -gene_id) %>%
    relocate(gene, .before = 1) %>%
    arrange(.data[[paste0("p_comparison_group_", LEVEL)]]) 

  cat("NEBULA analysis completed.\n")  
  cat("Batch completed successfully!\n")
  cat("Genes tested:", nrow(results), "\n")
  
}, error = function(e) {
  cat("Error in NEBULA analysis:", conditionMessage(e), "\n")
  # Create empty results with error message
  # base metadata columns
  meta_cols <- data.frame(
    gene           = batch_genes,
    stringsAsFactors = FALSE
  )

  # dynamic columns per comparison level
  dyn_cols <- lapply(LEVEL, function(lv) {
    lv <- toupper(lv)
    data.frame(
      !!paste0("p_comparison_group_", lv)          := NA_real_,
      !!paste0("log2FC_comparison_group_", lv)     := NA_real_,
      !!paste0("abs_log2FC_comparison_group_", lv) := NA_real_,
      !!paste0("neg_log10_pval_", lv)             := NA_real_
    )
  })

  # bind metadata + dynamic cols
  results <- cbind(meta_cols, do.call(cbind, dyn_cols))
  
})

# Save results
write.csv(results, results_file, row.names = FALSE, quote = FALSE)

# Create batch summary
batch_summary <- list(
  batch_number = batch_number,
  total_batches = total_batches,
  cell_type = cell_type,
  comparison = comparison,
  genes_tested = nrow(results),
  start_time = Sys.time(),
  custom_gene_list = use_custom_genes,
  include_offset = include_offset
)

writeLines(
  c(
    paste("NEBULA Batch Analysis Summary"),
    paste(rep("=", 40), collapse=""),
    paste("Batch:", batch_number, "of", total_batches),
    paste("Cell Type:", cell_type),
    paste("Comparison:", comparison),
    paste("Genes Tested:", batch_summary$genes_tested),
    paste("Custom Gene List:", use_custom_genes),
    paste("Include Offset:", include_offset),
    paste("Model Formula:", formula_str),
    paste("Analysis completed:", Sys.time())
  ),
  summary_file
)

cat("Batch", batch_number, "completed successfully!\n")
cat("Results saved to:", results_file, "\n")
cat("Summary saved to:", summary_file, "\n")

sink()