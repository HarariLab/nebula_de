## Capture the output and error logs
output_log <- file(snakemake@log[["stdout"]], open="wt")
error_log <- file(snakemake@log[["stderr"]], open="wt")
sink(output_log, type = "output")
sink(error_log, type = "message")

# Load required libraries
suppressPackageStartupMessages({
  library(dplyr)
  library(data.table)
  library(janitor)
})

# Get parameters from Snakemake
batch_result_files <- snakemake@input$batch_results
combined_results_file <- snakemake@output$combined_results

cell_type <- snakemake@params$cell_type
comparison <- snakemake@params$comparison
total_batches <- snakemake@params$total_batches
custom_gene_list <- snakemake@params$custom_gene_list
adjust_method <- snakemake@params$adjust_method

# Load configuration
config <- snakemake@config
nebula_params <- config$nebula_params

use_custom_genes <- !is.null(custom_gene_list) && custom_gene_list != ""

cat("=== Combining NEBULA Batch Results ===\n")
cat("Cell type:", cell_type, "\n")
cat("Comparison:", comparison, "\n") 
cat("Total batches:", total_batches, "\n")
cat("Batch result files:", length(batch_result_files), "\n")

# Load and combine all batch results
all_batch_results <- list()
batch_info <- list()

for(i in seq_along(batch_result_files)) {
  batch_file <- batch_result_files[i]
  batch_num <- i
  
  cat("Loading batch", batch_num, "results from:", batch_file, "\n")
  
  if(file.exists(batch_file)) {
    batch_data <- fread(batch_file)
    
    if(nrow(batch_data) > 0) {
      all_batch_results[[batch_num]] <- batch_data
      
      # Store batch info
      batch_info[[batch_num]] <- list(
        batch_number = batch_num,
        genes_tested = nrow(batch_data),
        file_path = batch_file
      )
      
      cat("  - Loaded", nrow(batch_data), "genes.", "\n")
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
cat("Combining results from", length(all_batch_results), "batches...\n")
combined_results <- rbindlist(all_batch_results, fill = TRUE)

# Deal with colnames issues
cn <- make_clean_names(colnames(combined_results))
colnames(combined_results) <- cn

print(colnames(combined_results))

# Remove batch_number column as it's no longer needed for the final results
if("batch_number" %in% colnames(combined_results)) {
  combined_results$batch_number <- NULL
}

cat("Total genes in combined results:", nrow(combined_results), "\n")

# Deal with unwanted characters in the contrast level
level <- gsub("_.*", "", comparison)
level <- make_clean_names(level)

# Recalculate q-values (FDR) across all genes
if(nrow(combined_results) > 0 && !all(is.na(combined_results[[paste0("p_comparison_group_", level)]]))) {
  cat("Recalculating FDR across all genes...\n")

  combined_results[[paste0("fdr_comparison_group_", level)]] <- p.adjust(
    combined_results[[paste0("p_comparison_group_", level)]], 
    method = adjust_method
  )
  
  # Update significance based on new q-values
  combined_results$significant <- (combined_results[[paste0("fdr_comparison_group_", level)]] < nebula_params$fdr_threshold) & 
                                  (combined_results[[paste0("abs_log2fc_comparison_group_", level)]] > nebula_params$lfc_threshold)
  
  # Sort by FDR
  combined_results <- combined_results[order(combined_results[[paste0("fdr_comparison_group_", level)]]), ]
  
  cat("Final significant genes:", sum(combined_results$significant, na.rm = TRUE), "\n")

} else {
  cat("No valid p-values found - keeping original results\n")
}

# Save combined results
cat("Saving combined results...\n")
write.csv(combined_results, combined_results_file, row.names = FALSE, quote = FALSE)
cat("Combined results saved to:", combined_results_file, "\n")

sink()