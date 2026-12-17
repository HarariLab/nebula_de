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
interaction_term <- if(!is.null(batch_data$interaction_term)) batch_data$interaction_term else ""
interaction_vars <- if(!is.null(batch_data$interaction_vars)) batch_data$interaction_vars else character(0)
has_interaction <- nzchar(interaction_term)

cat("Batch data loaded:\n")
cat("  Genes in batch:", length(batch_genes), "\n")
cat("  Cells:", ncol(count_matrix), "\n")
cat("  Contrast level:", contrast_level, "\n")
cat("  Reference level:", reference_level, "\n")
cat("  Interaction:", ifelse(has_interaction, interaction_term, "None (additive)"), "\n")
cat("\n")

# Check if this is an empty batch
if(length(batch_genes) == 0 || nrow(count_matrix) == 0) {
  cat("Empty batch detected - creating empty results\n")
  
  # Create empty results dataframe with just the gene column
  # The actual statistics columns will be added when batches are combined
  empty_results <- data.frame(
    gene = character(0),
    stringsAsFactors = FALSE
  )
  
  write.csv(empty_results, results_file, row.names = FALSE, quote = FALSE)
  writeLines("Empty batch - no genes to test", summary_file)
  
  cat("Empty results saved\n")
  sink()
  sink(type = "message")
  quit(save = "no", status = 0)
}

# Group cells for NEBULA (if not already grouped).
# group_cell() reorders cells by individual, so the offset must be passed too:
# otherwise it keeps the original order and is applied to the wrong cells.
cat("Preparing data for NEBULA...\n")
data_summary <- group_cell(
  count = count_matrix,
  id = metadata[[id_column]],
  pred = design_matrix,
  offset = offset_values
)

# Handle NULL return from group_cell (means data is already grouped)
if(is.null(data_summary)) {
  data_summary <- list(
    count = count_matrix,
    id = metadata[[id_column]],
    pred = design_matrix,
    offset = offset_values
  )
}

# Run NEBULA
cat("Running NEBULA analysis on", nrow(count_matrix), "genes...\n")
cat("Using model:", model, "with method:", method, "\n")

tryCatch({
  # Run NEBULA with or without offset
  if(include_offset && !is.null(data_summary$offset)) {
    cat("Including offset in model\n")
    re <- nebula(
      data_summary$count,
      data_summary$id,
      pred = data_summary$pred,
      offset = data_summary$offset,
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

  # Keep NEBULA's convergence code. Values <= -20 mean the fit may have failed;
  # combine_gene_batches.R excludes those genes from the multiple testing correction.
  results$convergence <- re$convergence
  results$converged <- !is.na(re$convergence) & re$convergence > -20
  cat("Genes that did not converge:", sum(!results$converged), "\n")

  # NEBULA's re$summary contains:
  #   - 'gene'    : character gene names (from rownames(count))
  #   - 'gene_id' : integer indices into the input matrix (redundant for us)
  # Drop the redundant integer 'gene_id'; keep 'gene' as the canonical column.
  if("gene_id" %in% colnames(results)) {
    results$gene_id <- NULL
  }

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
    
    # Skip the 'gene' column - make sure it stays as 'gene'
    if(tolower(col) == "gene" || col == "gene_id") {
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
      var_clean <- gsub("[^[:alnum:]]+", "_", var_clean)
      var_clean <- gsub("^_|_$", "", var_clean)
      
      # Reconstruct the column name - keep lowercase for statistic type
      new_cols[i] <- paste0(tolower(stat_type), var_clean)
    } else {
      # For any other columns, just standardize
      new_cols[i] <- tolower(col)
      new_cols[i] <- gsub("[^[:alnum:]]+", "_", new_cols[i])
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
  
  # Now identify which column corresponds to our main contrast
  # The contrast column will contain the comparison_group variable name + contrast level
  
  # Standardize the expected column patterns
  contrast_level_clean <- tolower(contrast_level)
  contrast_level_clean <- gsub("[^[:alnum:]]", "_", contrast_level_clean)
  contrast_level_clean <- gsub("_+", "_", contrast_level_clean)
  contrast_level_clean <- gsub("^_|_$", "", contrast_level_clean)
  
  # Look for columns that likely contain our contrast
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
  
  # Add calculated columns for the main contrast (but not duplicates)
  if(length(logfc_contrast_col) > 0 && length(p_contrast_col) > 0) {
    # Add absolute logFC (using the actual column name, no double underscore)
    abs_col_name <- sub("^logfc", "abs_logfc", logfc_contrast_col[1])
    results[[abs_col_name]] <- abs(results[[logfc_contrast_col[1]]])

    # Add negative log10 p-value for volcano plots (no double underscore)
    neg_log_col_name <- sub("^p", "neg_log10_p", p_contrast_col[1])
    results[[neg_log_col_name]] <- -log10(pmax(results[[p_contrast_col[1]]], .Machine$double.xmin))

    cat("\nAdded calculated columns:\n")
    cat("  ", abs_col_name, "\n")
    cat("  ", neg_log_col_name, "\n")

    # Store column names for later use
    contrast_cols_info <- list(
      logfc = logfc_contrast_col[1],
      p = p_contrast_col[1],
      se = ifelse(length(se_contrast_col) > 0, se_contrast_col[1], NA)
    )
  } else {
    contrast_cols_info <- list(logfc = NA, p = NA, se = NA)
  }

  # Detect interaction columns (when the model includes an interaction term).
  # NEBULA encodes interactions as a single column whose name contains all
  # participating atoms after the same lowercase + alnum->underscore
  # normalization applied above.
  interaction_cols_info <- list(logfc = NA, p = NA, se = NA)
  if(has_interaction && length(interaction_vars) >= 2) {
    atom_patterns <- vapply(interaction_vars, function(v) {
      vc <- tolower(v)
      vc <- gsub("[^[:alnum:]]+", "_", vc)
      gsub("^_|_$", "", vc)
    }, character(1))

    candidate_logfc <- grep("^logfc_", colnames(results), value = TRUE)
    # Keep only columns containing every atom pattern.
    for(a in atom_patterns) {
      candidate_logfc <- grep(a, candidate_logfc, value = TRUE)
    }
    # Drop main-effect columns: an interaction column has at least two
    # atom-occurrences separated by non-atom characters; we approximate this by
    # requiring the column name to be strictly longer than a pure main-effect
    # column for any single atom (otherwise the longest-atom column would match).
    if(length(candidate_logfc) > 0) {
      # Score by number of distinct atom matches; interaction = all atoms present
      atom_hits <- vapply(candidate_logfc, function(col) {
        sum(vapply(atom_patterns, function(a) grepl(a, col), logical(1)))
      }, integer(1))
      candidate_logfc <- candidate_logfc[atom_hits == length(atom_patterns)]
    }

    if(length(candidate_logfc) >= 1) {
      interaction_logfc_col <- candidate_logfc[1]
      interaction_p_col  <- sub("^logfc_", "p_",  interaction_logfc_col)
      interaction_se_col <- sub("^logfc_", "se_", interaction_logfc_col)

      cat("\nIdentified interaction columns:\n")
      cat("  LogFC:", interaction_logfc_col, "\n")
      if(interaction_p_col %in% colnames(results))  cat("  P-value:", interaction_p_col, "\n")
      if(interaction_se_col %in% colnames(results)) cat("  SE:", interaction_se_col, "\n")

      abs_int_name <- sub("^logfc", "abs_logfc", interaction_logfc_col)
      results[[abs_int_name]] <- abs(results[[interaction_logfc_col]])
      if(interaction_p_col %in% colnames(results)) {
        neg_int_name <- sub("^p", "neg_log10_p", interaction_p_col)
        results[[neg_int_name]] <- -log10(pmax(results[[interaction_p_col]], .Machine$double.xmin))
      }

      interaction_cols_info <- list(
        logfc = interaction_logfc_col,
        p     = if(interaction_p_col  %in% colnames(results)) interaction_p_col  else NA,
        se    = if(interaction_se_col %in% colnames(results)) interaction_se_col else NA
      )
    } else {
      cat("\nWARNING: no NEBULA column matched all interaction atoms (",
          paste(atom_patterns, collapse = ", "), "). The interaction term may not have been estimable.\n", sep = "")
    }
  }
  
  # Remove gene_id if it exists (redundant with gene column)
  if("gene_id" %in% colnames(results)) {
    results <- results %>% select(-gene_id)
  }
  
  # Ensure gene column is first and properly named
  results <- results %>%
    relocate(gene, .before = 1)
  
  # Sort by p-value of the main contrast if available
  if(!is.na(contrast_cols_info$p) && contrast_cols_info$p %in% colnames(results)) {
    results <- results %>%
      arrange(.data[[contrast_cols_info$p]])
  }
  
  cat("\nFinal column names:\n")
  cat(paste("  ", colnames(results), collapse = "\n"), "\n")
  
  cat("NEBULA analysis completed successfully\n")
  cat("Genes tested:", nrow(results), "\n")
  
  # Find significant genes (p < 0.05 before multiple testing correction)
  # Use the stored contrast column info
  if(!is.na(contrast_cols_info$p) && contrast_cols_info$p %in% colnames(results)) {
    sig_genes <- sum(results[[contrast_cols_info$p]] < 0.05, na.rm = TRUE)
    cat("Genes with p < 0.05:", sig_genes, "\n")
  }
  
}, error = function(e) {
  # A batch where every gene is below NEBULA's expression filter is not a
  # failure: write an empty result, which the combine step skips.
  if(grepl("No gene passed the filtering", conditionMessage(e), fixed = TRUE)) {
    cat("No gene in this batch passed NEBULA's expression filter - creating empty results\n")
    results <<- data.frame(gene = character(0), stringsAsFactors = FALSE)
  } else {
    # Any other error must stop the job. Continuing would drop this batch's genes
    # from the final table and change the multiple testing correction.
    cat("Error in NEBULA analysis:", conditionMessage(e), "\n")
    stop("NEBULA failed for ", cell_type, ", ", comparison, ", batch ", batch_number,
         ": ", conditionMessage(e), call. = FALSE)
  }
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
  paste("Interaction:", ifelse(has_interaction, interaction_term, "None")),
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