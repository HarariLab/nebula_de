## Capture the output and error logs
output_log <- file(snakemake@log[["stdout"]], open="wt")
error_log <- file(snakemake@log[["stderr"]], open="wt")
sink(output_log, type = "output")
sink(error_log, type = "message")

# Load required libraries
suppressPackageStartupMessages({
  library(dplyr)
  library(data.table)
})

# Get parameters from Snakemake
batch_result_files <- snakemake@input$batch_results
combined_results_file <- snakemake@output$combined_results
significant_genes_file <- snakemake@output$significant_genes
significant_genes_interaction_file <- snakemake@output$significant_genes_interaction

cell_type <- snakemake@params$cell_type
comparison <- snakemake@params$comparison
total_batches <- snakemake@params$total_batches
custom_gene_list <- snakemake@params$custom_gene_list
adjust_method <- snakemake@params$adjust_method
interaction <- snakemake@params$interaction

# Load configuration
config <- snakemake@config
nebula_params <- config$nebula_params
fdr_threshold <- nebula_params$fdr_threshold
lfc_threshold <- nebula_params$lfc_threshold
target_variable <- config$target_variable

use_custom_genes <- !is.null(custom_gene_list) && custom_gene_list != ""
has_interaction <- !is.null(interaction) && interaction != "" && interaction != "none"

cat("=== Combining NEBULA Batch Results ===\n")
cat("Cell type:", cell_type, "\n")
cat("Comparison:", comparison, "\n") 
cat("Total batches:", total_batches, "\n")
cat("Batch result files:", length(batch_result_files), "\n")
cat("FDR threshold:", fdr_threshold, "\n")
cat("LogFC threshold:", lfc_threshold, "\n")
cat("Adjustment method:", adjust_method, "\n")
cat("\n")

# Load and combine all batch results
all_batch_results <- list()
batch_info <- list()

for(i in seq_along(batch_result_files)) {
  batch_file <- batch_result_files[i]
  batch_num <- i
  
  cat("Loading batch", batch_num, "results from:", basename(batch_file), "\n")
  
  if(file.exists(batch_file)) {
    batch_data <- fread(batch_file, stringsAsFactors = FALSE)
    
    if(nrow(batch_data) > 0) {
      # Ensure gene column is properly named
      if("gene.1" %in% colnames(batch_data)) {
        # If gene.1 exists, it's the real gene column
        batch_data$gene <- batch_data$gene.1
        batch_data$gene.1 <- NULL
      } else if("gene_id" %in% colnames(batch_data) && !"gene" %in% colnames(batch_data)) {
        # If only gene_id exists, rename it to gene
        setnames(batch_data, "gene_id", "gene")
      }
      
      # Store the batch
      all_batch_results[[batch_num]] <- batch_data
      
      # Store batch info
      batch_info[[batch_num]] <- list(
        batch_number = batch_num,
        genes_tested = nrow(batch_data),
        file_path = batch_file
      )
      
      cat("  - Loaded", nrow(batch_data), "genes\n")
      cat("  - Columns:", paste(colnames(batch_data), collapse = ", "), "\n")
    } else {
      cat("  - Empty batch\n")
      batch_info[[batch_num]] <- list(
        batch_number = batch_num,
        genes_tested = 0,
        file_path = batch_file
      )
    }
  } else {
    cat("  - File not found:", batch_file, "\n")
  }
}

if(length(all_batch_results) == 0) {
  stop("No batch results found!")
}

# Combine all results
cat("\nCombining results from", length(all_batch_results), "batches...\n")

# Use rbindlist with use.names=TRUE and fill=TRUE to handle any column differences
combined_results <- rbindlist(all_batch_results, use.names = TRUE, fill = TRUE)

# Clean up any duplicate gene columns that might have been created
if("gene.1" %in% colnames(combined_results)) {
  # If gene.1 exists and gene is empty/NA, use gene.1
  if(all(is.na(combined_results$gene)) || all(combined_results$gene == "")) {
    combined_results$gene <- combined_results$gene.1
  }
  combined_results$gene.1 <- NULL
}

# Remove batch_number column if it exists
if("batch_number" %in% colnames(combined_results)) {
  combined_results$batch_number <- NULL
}

cat("Total genes in combined results:", nrow(combined_results), "\n")

# Display available columns
cat("\nColumns in combined results:\n")
available_cols <- colnames(combined_results)
cat(paste("  ", available_cols, collapse = "\n"), "\n")

# Identify the main contrast columns
# Look for comparison_group columns (these are our main contrast)
logfc_contrast_col <- grep("^logfc_comparison_group", available_cols, value = TRUE)[1]
p_contrast_col <- grep("^p_comparison_group", available_cols, value = TRUE)[1]
se_contrast_col <- grep("^se_comparison_group", available_cols, value = TRUE)[1]
abs_logfc_col <- grep("^abs_logfc_comparison_group", available_cols, value = TRUE)[1]
neg_log10_p_col <- grep("^neg_log10_p_comparison_group", available_cols, value = TRUE)[1]

cat("\nIdentified main contrast columns:\n")
cat("  LogFC:", logfc_contrast_col, "\n")
cat("  P-value:", p_contrast_col, "\n")
cat("  SE:", se_contrast_col, "\n")
cat("  Abs LogFC:", abs_logfc_col, "\n")
cat("  Neg log10 P:", neg_log10_p_col, "\n")

# Genes whose NEBULA fit did not converge keep their estimates and raw p-values,
# but get no adjusted p-value and are never called significant.
if(!"converged" %in% colnames(combined_results) || any(is.na(combined_results$converged))) {
  stop("Batch results have no convergence information. They were created by an older ",
       "version of run_nebula_de_batch.R and must be rerun.")
}
adjust_converged <- function(p) {
  p[!combined_results$converged] <- NA
  p.adjust(p, method = adjust_method)
}
cat("\nGenes excluded from the correction (not converged):", sum(!combined_results$converged), "\n")

# Calculate adjusted p-values for the main contrast
cat("\n=== Calculating adjusted p-values ===\n")

if(!is.na(p_contrast_col) && p_contrast_col %in% colnames(combined_results) && 
   !all(is.na(combined_results[[p_contrast_col]]))) {
  
  # Calculate adjusted p-values for the main contrast
  padj_col_name <- sub("^p_", "padj_", p_contrast_col)
  combined_results[[padj_col_name]] <- adjust_converged(combined_results[[p_contrast_col]])
  
  cat("P-value adjustment method:", adjust_method, "\n")
  cat("Created column:", padj_col_name, "\n")
  cat("Genes with padj < 0.05:", sum(combined_results[[padj_col_name]] < 0.05, na.rm = TRUE), "\n")
  cat("Genes with padj < 0.01:", sum(combined_results[[padj_col_name]] < 0.01, na.rm = TRUE), "\n")
  
  # Determine significance based on adjusted p-value and logFC thresholds
  if(!is.na(abs_logfc_col) && abs_logfc_col %in% colnames(combined_results)) {
    combined_results$significant <- (combined_results[[padj_col_name]] < fdr_threshold) & 
                                   (combined_results[[abs_logfc_col]] > lfc_threshold)
    
    # Count up/down regulated
    if(!is.na(logfc_contrast_col) && logfc_contrast_col %in% colnames(combined_results)) {
      sig_up <- sum(combined_results$significant & combined_results[[logfc_contrast_col]] > 0, na.rm = TRUE)
      sig_down <- sum(combined_results$significant & combined_results[[logfc_contrast_col]] < 0, na.rm = TRUE)
      
      cat("\nSignificant genes (padj <", fdr_threshold, "& |logFC| >", lfc_threshold, "):\n")
      cat("  Total:", sum(combined_results$significant, na.rm = TRUE), "\n")
      cat("  Upregulated:", sig_up, "\n")
      cat("  Downregulated:", sig_down, "\n")
    } else {
      cat("Significant genes (padj <", fdr_threshold, "& |logFC| >", lfc_threshold, "):",
          sum(combined_results$significant, na.rm = TRUE), "\n")
    }
  } else {
    # If abs_logfc column is missing, just use padj threshold
    combined_results$significant <- combined_results[[padj_col_name]] < fdr_threshold
    cat("Significant genes (padj <", fdr_threshold, "):", sum(combined_results$significant, na.rm = TRUE), "\n")
  }
  
  # Genes without an adjusted p-value are not significant
  combined_results$significant[is.na(combined_results$significant)] <- FALSE

  # Sort by adjusted p-value
  combined_results <- combined_results[order(combined_results[[padj_col_name]]), ]
  
} else {
  stop("No valid p-values found for the main contrast in ", cell_type, ", ", comparison)
}

# Also calculate adjusted p-values for all other p-value columns (covariates, intercept)
cat("\nCalculating adjusted p-values for other variables...\n")
other_p_cols <- grep("^p_", colnames(combined_results), value = TRUE)
# Exclude the main contrast column (already done)
if(!is.na(p_contrast_col)) {
  other_p_cols <- setdiff(other_p_cols, p_contrast_col)
}

for(p_col in other_p_cols) {
  if(!all(is.na(combined_results[[p_col]]))) {
    # Create corresponding padj column
    padj_col <- sub("^p_", "padj_", p_col)
    combined_results[[padj_col]] <- adjust_converged(combined_results[[p_col]])
    cat("  Created", padj_col, "from", p_col, "\n")
  }
}

# Identify the interaction term columns (when an interaction was configured)
# and compute a separate significance flag for downstream gene-list output.
interaction_cols <- list(logfc = NA, p = NA, padj = NA, abs_logfc = NA)
if(has_interaction) {
  combined_results$significant_interaction <- FALSE
  raw_atoms <- strsplit(interaction, ":", fixed = TRUE)[[1]]
  raw_atoms <- trimws(raw_atoms)
  raw_atoms <- raw_atoms[raw_atoms != ""]
  interaction_atoms <- vapply(raw_atoms, function(v) {
    if(v == "comparison_group" || v == target_variable) "comparison_group" else v
  }, character(1))
  atom_patterns <- vapply(interaction_atoms, function(v) {
    vc <- tolower(v)
    vc <- gsub("[^[:alnum:]]+", "_", vc)
    gsub("^_|_$", "", vc)
  }, character(1))

  candidate_logfc <- grep("^logfc_", colnames(combined_results), value = TRUE)
  for(a in atom_patterns) candidate_logfc <- grep(a, candidate_logfc, value = TRUE)
  if(length(candidate_logfc) > 0) {
    atom_hits <- vapply(candidate_logfc, function(col) {
      sum(vapply(atom_patterns, function(a) grepl(a, col), logical(1)))
    }, integer(1))
    candidate_logfc <- candidate_logfc[atom_hits == length(atom_patterns)]
  }

  if(length(candidate_logfc) >= 1) {
    interaction_cols$logfc     <- candidate_logfc[1]
    interaction_cols$p         <- sub("^logfc_", "p_",         interaction_cols$logfc)
    interaction_cols$padj      <- sub("^logfc_", "padj_",      interaction_cols$logfc)
    interaction_cols$abs_logfc <- sub("^logfc_", "abs_logfc_", interaction_cols$logfc)

    cat("\nIdentified interaction columns:\n")
    cat("  LogFC:", interaction_cols$logfc, "\n")
    cat("  P-value:", interaction_cols$p, "\n")
    cat("  Padj:", interaction_cols$padj, "\n")
    cat("  Abs LogFC:", interaction_cols$abs_logfc, "\n")

    have_all <- all(c(interaction_cols$padj, interaction_cols$abs_logfc) %in% colnames(combined_results))
    if(have_all) {
      combined_results$significant_interaction <-
        (combined_results[[interaction_cols$padj]]      < fdr_threshold) &
        (combined_results[[interaction_cols$abs_logfc]] > lfc_threshold)
      combined_results$significant_interaction[is.na(combined_results$significant_interaction)] <- FALSE
      cat("Interaction-significant genes (padj <", fdr_threshold, "& |logFC| >", lfc_threshold, "):",
          sum(combined_results$significant_interaction, na.rm = TRUE), "\n")
    } else {
      cat("WARNING: interaction padj or abs_logfc column missing — cannot compute interaction significance.\n")
    }
  } else {
    cat("\nWARNING: no NEBULA column matched all interaction atoms (",
        paste(atom_patterns, collapse = ", "),
        ") — interaction term may not have been estimable. ",
        "Interaction significant-genes file will be empty.\n", sep = "")
  }
}

# Order columns in a logical way
cat("\n=== Organizing output columns ===\n")

# Start with gene column
col_order <- "gene"

# Get all column names
all_cols <- colnames(combined_results)

# Group columns by type and variable
logfc_cols <- sort(grep("^logfc_", all_cols, value = TRUE))
se_cols <- sort(grep("^se_", all_cols, value = TRUE))
p_cols <- sort(grep("^p_", all_cols, value = TRUE))
padj_cols <- sort(grep("^padj_", all_cols, value = TRUE))
abs_cols <- sort(grep("^abs_", all_cols, value = TRUE))
neg_log_cols <- sort(grep("^neg_log", all_cols, value = TRUE))

# Add significant flags if they exist
other_cols <- character(0)
if("significant" %in% all_cols) {
  other_cols <- c(other_cols, "significant")
}
if("significant_interaction" %in% all_cols) {
  other_cols <- c(other_cols, "significant_interaction")
}

# Any remaining columns
remaining_cols <- setdiff(all_cols, c(col_order, logfc_cols, se_cols, p_cols, padj_cols, abs_cols, neg_log_cols, other_cols))
if(length(remaining_cols) > 0) {
  other_cols <- c(other_cols, remaining_cols)
}

# Combine in logical order
col_order <- c(col_order, logfc_cols, se_cols, p_cols, padj_cols, abs_cols, neg_log_cols, other_cols)

# Ensure we have all columns
col_order <- intersect(col_order, all_cols)

# Reorder columns
combined_results <- combined_results[, col_order, with = FALSE]

# Save combined results with adjusted p-values
cat("\n=== Saving results ===\n")
write.csv(combined_results, combined_results_file, row.names = FALSE, quote = FALSE)
cat("Complete results saved to:", basename(combined_results_file), "\n")

# Extract and save significant genes list
if("significant" %in% colnames(combined_results) && "gene" %in% colnames(combined_results)) {
  significant_genes <- combined_results[combined_results$significant == TRUE, ]$gene
  
  # Remove any NA gene names
  significant_genes <- significant_genes[!is.na(significant_genes) & significant_genes != ""]
  
  if(length(significant_genes) > 0) {
    # Save one gene per line
    writeLines(significant_genes, significant_genes_file)
    cat("Significant genes list saved to:", basename(significant_genes_file), "\n")
    cat("  Number of genes:", length(significant_genes), "\n")
    
    # Show first few significant genes
    if(length(significant_genes) <= 10) {
      cat("  Genes:", paste(significant_genes, collapse = ", "), "\n")
    } else {
      cat("  First 10 genes:", paste(head(significant_genes, 10), collapse = ", "), "...\n")
    }
  } else {
    # Create empty file if no significant genes
    writeLines(character(0), significant_genes_file)
    cat("No significant genes found - created empty file\n")
  }
} else {
  # Create empty file if significance not calculated
  writeLines(character(0), significant_genes_file)
  cat("Significance not calculated or gene column missing - created empty file\n")
}

# Write the interaction-significant genes file (always, possibly empty).
# Only populated when an interaction was configured for this run AND the
# interaction term was successfully estimated.
if(has_interaction &&
   "significant_interaction" %in% colnames(combined_results) &&
   "gene" %in% colnames(combined_results)) {
  significant_interaction_genes <- combined_results[combined_results$significant_interaction == TRUE, ]$gene
  significant_interaction_genes <- significant_interaction_genes[
    !is.na(significant_interaction_genes) & significant_interaction_genes != ""]

  if(length(significant_interaction_genes) > 0) {
    writeLines(significant_interaction_genes, significant_genes_interaction_file)
    cat("Interaction-significant genes list saved to:",
        basename(significant_genes_interaction_file), "\n")
    cat("  Number of genes:", length(significant_interaction_genes), "\n")
  } else {
    writeLines(character(0), significant_genes_interaction_file)
    cat("No interaction-significant genes found - created empty file\n")
  }
} else {
  # No interaction configured (or no significance computed) — empty placeholder.
  writeLines(character(0), significant_genes_interaction_file)
  cat("Interaction-significant genes file created (empty — no interaction in this run)\n")
}

# Print final summary
cat("\n=== Final Summary ===\n")
cat("Cell type:", cell_type, "\n")
cat("Comparison:", comparison, "\n")
cat("Total genes tested:", nrow(combined_results), "\n")

# Find the padj column for the main contrast
padj_contrast_col <- grep("^padj_comparison_group", colnames(combined_results), value = TRUE)[1]

if("significant" %in% colnames(combined_results) && sum(combined_results$significant, na.rm = TRUE) > 0) {
  sig_data <- combined_results[combined_results$significant == TRUE, ]
  
  cat("\nTop significant genes (by padj):\n")
  top_genes <- head(sig_data, 5)
  
  # Use the actual column names we found earlier
  if(!is.na(logfc_contrast_col) && !is.na(padj_contrast_col)) {
    for(i in 1:nrow(top_genes)) {
      cat(sprintf("  %s: logFC=%.3f, padj=%.3e\n", 
                  top_genes$gene[i], 
                  top_genes[[logfc_contrast_col]][i], 
                  top_genes[[padj_contrast_col]][i]))
    }
  }
}

cat("\nAnalysis complete!\n")

# Close log files
sink()
sink(type = "message")