## Capture the output and error logs
output_log <- file(snakemake@log[["stdout"]], open="wt")
error_log <- file(snakemake@log[["stderr"]], open="wt")
sink(output_log, type = "output")
sink(error_log, type = "message")

# Load required libraries
suppressPackageStartupMessages({
  library(nebula)
  library(Matrix)
  library(qs)
  library(dplyr)
})

# Get parameters from Snakemake
preprocessed_file <- snakemake@input$preprocessed_data
results_file <- snakemake@output$results
summary_file <- snakemake@output$summary

# Model parameters
model <- snakemake@params$model
method <- snakemake@params$method
cell_type <- snakemake@params$cell_type
comparison <- snakemake@params$comparison
batch_number <- snakemake@params$batch_number
total_batches <- snakemake@params$total_batches
include_offset <- snakemake@params$include_offset

cat("=== NEBULA Batch Processing ===\n")
cat("Cell type:", cell_type, "\n")
cat("Comparison:", comparison, "\n")
cat("Batch:", batch_number, "of", total_batches, "\n")
cat("Model:", model, "\n")
cat("Method:", method, "\n")
cat("Include offset:", include_offset, "\n")
cat("\n")

# Load preprocessed data for this batch
cat("Loading preprocessed data from:", basename(preprocessed_file), "\n")
batch_data <- qread(preprocessed_file)

# Extract components
count_matrix <- batch_data$count_matrix
metadata <- batch_data$metadata
design_matrix <- batch_data$design_matrix
batch_genes <- batch_data$batch_genes
id_column <- batch_data$id_column
offset_values <- batch_data$offset_values
contrast_level <- batch_data$contrast_level
reference_level <- batch_data$reference_level

cat("Batch data loaded:\n")
cat("  Genes in batch:", length(batch_genes), "\n")
cat("  Cells:", ncol(count_matrix), "\n")
cat("  Contrast level:", contrast_level, "\n")
cat("  Reference level:", reference_level, "\n")
cat("\n")

# Check if this is an empty batch
if(length(batch_genes) == 0 || nrow(count_matrix) == 0) {
  cat("Empty batch detected - creating empty results\n")
  
  # Create empty results dataframe with standardized columns
  empty_results <- data.frame(
    gene = character(0),
    logfc_contrast = numeric(0),
    se_contrast = numeric(0),
    p_contrast = numeric(0),
    abs_logfc_contrast = numeric(0),
    neg_log10_p_contrast = numeric(0),
    stringsAsFactors = FALSE
  )
  
  write.csv(empty_results, results_file, row.names = FALSE, quote = FALSE)
  writeLines("Empty batch - no genes to test", summary_file)
  
  cat("Empty results saved\n")
  sink()
  sink(type = "message")
  quit(save = "no", status = 0)
}

# Group cells for NEBULA (if not already grouped)
cat("Preparing data for NEBULA...\n")
data_summary <- group_cell(
  count = count_matrix,
  id = metadata[[id_column]],
  pred = design_matrix
)

# Handle NULL return from group_cell (means data is already grouped)
if(is.null(data_summary)) {
  data_summary <- list(
    count = count_matrix,
    id = metadata[[id_column]],
    pred = design_matrix
  )
}

# Run NEBULA
cat("Running NEBULA analysis on", nrow(count_matrix), "genes...\n")
cat("Using model:", model, "with method:", method, "\n")

tryCatch({
  # Run NEBULA with or without offset
  if(include_offset && !is.null(offset_values)) {
    cat("Including offset in model\n")
    re <- nebula(
      data_summary$count,
      data_summary$id,
      pred = data_summary$pred,
      offset = offset_values,
      model = model,
      method = method,
      verbose = TRUE
    )
  } else {
    cat("Running without offset\n")
    re <- nebula(
      data_summary$count,
      data_summary$id,
      pred = data_summary$pred,
      offset = NULL,
      model = model,
      method = method,
      verbose = TRUE
    )
  }
  
  # Extract and process results
  results <- re$summary
  
  # Get original column names
  orig_cols <- colnames(results)
  cat("\nOriginal NEBULA column names:\n")
  cat(paste("  ", orig_cols, collapse = "\n"), "\n")
  
  # Standardize ALL column names to lowercase with underscores
  # This handles contrast levels, covariates, and intercept consistently
  
  # Create a mapping of old to new column names
  new_cols <- orig_cols
  
  # Process each column name
  for(i in seq_along(new_cols)) {
    col <- new_cols[i]
    
    # Skip the 'gene' column
    if(col == "gene" || col == "gene_id") {
      new_cols[i] <- "gene"
      next
    }
    
    # For statistics columns (logFC_, p_, se_), standardize them
    if(grepl("^(logFC_|p_|se_)", col)) {
      # Extract the statistic type and the variable part
      stat_type <- sub("^(logFC_|p_|se_).*", "\\1", col)
      var_part <- sub("^(logFC_|p_|se_)", "", col)
      
      # Convert to lowercase and replace special characters
      var_clean <- tolower(var_part)
      var_clean <- gsub("[^[:alnum:]]", "_", var_clean)
      var_clean <- gsub("_+", "_", var_clean)
      var_clean <- gsub("^_|_$", "", var_clean)
      
      # Reconstruct the column name
      new_cols[i] <- paste0(stat_type, var_clean)
    } else {
      # For any other columns, just standardize
      new_cols[i] <- tolower(col)
      new_cols[i] <- gsub("[^[:alnum:]]", "_", new_cols[i])
      new_cols[i] <- gsub("_+", "_", new_cols[i])
      new_cols[i] <- gsub("^_|_$", "", new_cols[i])
    }
  }
  
  cat("\nColumn name mapping:\n")
  for(i in seq_along(orig_cols)) {
    if(orig_cols[i] != new_cols[i]) {
      cat("  ", orig_cols[i], " -> ", new_cols[i], "\n", sep = "")
    }
  }
  
  # Apply the new column names
  colnames(results) <- new_cols
  
  # Now we need to identify which column corresponds to our contrast
  # The contrast column will contain the comparison_group variable name + contrast level
  
  # Standardize the expected column patterns
  contrast_level_clean <- tolower(contrast_level)
  contrast_level_clean <- gsub("[^[:alnum:]]", "_", contrast_level_clean)
  contrast_level_clean <- gsub("_+", "_", contrast_level_clean)
  contrast_level_clean <- gsub("^_|_$", "", contrast_level_clean)
  
  # Look for columns that likely contain our contrast
  # This will be "comparison_group" + contrast level (after NEBULA processing)
  expected_pattern <- paste0("comparison_group", contrast_level_clean)
  expected_pattern_alt <- paste0("comparisongroup", contrast_level_clean)
  
  cat("\nLooking for contrast columns with pattern containing:", expected_pattern, "or", expected_pattern_alt, "\n")
  
  # Find the main contrast columns
  logfc_contrast_col <- grep(paste0("^logfc_.*", expected_pattern), new_cols, value = TRUE, ignore.case = TRUE)
  if(length(logfc_contrast_col) == 0) {
    logfc_contrast_col <- grep(paste0("^logfc_.*", expected_pattern_alt), new_cols, value = TRUE, ignore.case = TRUE)
  }
  
  p_contrast_col <- grep(paste0("^p_.*", expected_pattern), new_cols, value = TRUE, ignore.case = TRUE)
  if(length(p_contrast_col) == 0) {
    p_contrast_col <- grep(paste0("^p_.*", expected_pattern_alt), new_cols, value = TRUE, ignore.case = TRUE)
  }
  
  se_contrast_col <- grep(paste0("^se_.*", expected_pattern), new_cols, value = TRUE, ignore.case = TRUE)
  if(length(se_contrast_col) == 0) {
    se_contrast_col <- grep(paste0("^se_.*", expected_pattern_alt), new_cols, value = TRUE, ignore.case = TRUE)
  }
  
  cat("\nIdentified contrast columns:\n")
  if(length(logfc_contrast_col) > 0) cat("  LogFC:", logfc_contrast_col[1], "\n")
  if(length(p_contrast_col) > 0) cat("  P-value:", p_contrast_col[1], "\n")
  if(length(se_contrast_col) > 0) cat("  SE:", se_contrast_col[1], "\n")
  
  # Add calculated columns for the main contrast
  if(length(logfc_contrast_col) > 0 && length(p_contrast_col) > 0) {
    # Add absolute logFC
    results[[paste0("abs_", logfc_contrast_col[1])]] <- abs(results[[logfc_contrast_col[1]]])
    
    # Add negative log10 p-value for volcano plots
    results[[paste0("neg_log10_", p_contrast_col[1])]] <- 
      -log10(pmax(results[[p_contrast_col[1]]], .Machine$double.xmin))
    
    # Also create simplified aliases for the main contrast
    results$logfc_contrast <- results[[logfc_contrast_col[1]]]
    results$p_contrast <- results[[p_contrast_col[1]]]
    if(length(se_contrast_col) > 0) {
      results$se_contrast <- results[[se_contrast_col[1]]]
    }
    results$abs_logfc_contrast <- abs(results$logfc_contrast)
    results$neg_log10_p_contrast <- -log10(pmax(results$p_contrast, .Machine$double.xmin))
  }
  
  # Remove gene_id if it exists (redundant with gene column)
  results <- results %>%
    select(-any_of(c("gene_id"))) %>%
    relocate(gene, .before = 1)
  
  # Sort by p-value of the main contrast if available
  if("p_contrast" %in% colnames(results)) {
    results <- results %>%
      arrange(p_contrast)
  }
  
  cat("\nFinal column names:\n")
  cat(paste("  ", colnames(results), collapse = "\n"), "\n")
  
  cat("NEBULA analysis completed successfully\n")
  cat("Genes tested:", nrow(results), "\n")
  
  # Find significant genes (p < 0.05 before multiple testing correction)
  if("p_contrast" %in% colnames(results)) {
    sig_genes <- sum(results$p_contrast < 0.05, na.rm = TRUE)
    cat("Genes with p < 0.05:", sig_genes, "\n")
  }
  
}, error = function(e) {
  cat("Error in NEBULA analysis:", conditionMessage(e), "\n")
  
  # Create results with NA values for all genes
  level_clean <- make.names(contrast_level)
  
  results <- data.frame(
    gene = batch_genes,
    stringsAsFactors = FALSE
  )
  
  results[[paste0("p_comparison_group_", level_clean)]] <- NA_real_
  results[[paste0("log2FC_comparison_group_", level_clean)]] <- NA_real_
  results[[paste0("abs_log2FC_comparison_group_", level_clean)]] <- NA_real_
  results[[paste0("neg_log10_p_comparison_group_", level_clean)]] <- NA_real_
  
  cat("Created results with NA values due to error\n")
})

# Save results
cat("\nSaving results...\n")
write.csv(results, results_file, row.names = FALSE, quote = FALSE)
cat("Results saved to:", basename(results_file), "\n")

# Create batch summary
summary_lines <- c(
  "NEBULA Batch Analysis Summary",
  paste(rep("=", 40), collapse = ""),
  paste("Batch:", batch_number, "of", total_batches),
  paste("Cell Type:", cell_type),
  paste("Comparison:", comparison),
  paste("Contrast Level:", contrast_level),
  paste("Reference Level:", reference_level),
  paste("Genes Tested:", nrow(results)),
  paste("Model:", model),
  paste("Method:", method),
  paste("Include Offset:", include_offset),
  paste("Analysis completed:", Sys.time()),
  paste(rep("=", 40), collapse = "")
)

writeLines(summary_lines, summary_file)
cat("Summary saved to:", basename(summary_file), "\n")

cat("\n=== Batch", batch_number, "completed successfully ===\n")

# Close log files
sink()
sink(type = "message")