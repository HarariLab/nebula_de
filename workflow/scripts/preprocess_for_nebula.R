## Capture the output and error logs
output_log <- file(snakemake@log[["stdout"]], open="wt")
error_log <- file(snakemake@log[["stderr"]], open="wt")
sink(output_log, type = "output")
sink(error_log, type = "message")

# Load required libraries
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(qs)
  library(dplyr)
})

# Get parameters from Snakemake
seurat_file <- snakemake@input$seurat_obj
preprocessed_file <- snakemake@output$preprocessed_data
summary_file <- snakemake@output$preprocessing_summary

# Parameters
id_column <- snakemake@params$id_column
target_variable <- snakemake@params$target_variable
comparison <- snakemake@params$comparison
covariates <- snakemake@params$covariates
baseline_level <- snakemake@params$baseline_level
cell_type <- snakemake@params$cell_type
total_batches <- snakemake@params$total_batches
custom_gene_list <- snakemake@params$custom_gene_list
include_offset <- snakemake@params$include_offset
offset_column <- snakemake@params$offset_column
min_cells <- snakemake@params$min_cells
min_expression <- snakemake@params$min_expression
strat_variable <- snakemake@params$strat_variable
strat_level    <- snakemake@params$strat_level
interaction    <- snakemake@params$interaction

# Handle optional parameters
has_baseline <- !is.null(baseline_level) && baseline_level != ""
use_custom_genes <- !is.null(custom_gene_list) && custom_gene_list != ""
has_interaction <- !is.null(interaction) && interaction != "" && interaction != "none"

cat("=== NEBULA Data Preprocessing ===\n")
cat("Cell type:", cell_type, "\n")
cat("Comparison:", comparison, "\n")
cat("Target variable:", target_variable, "\n")
cat("Stratum:", ifelse(strat_level == "all", "all (unstratified)", paste(strat_variable, "==", strat_level)), "\n")
cat("Interaction:", ifelse(has_interaction, interaction, "None (additive model)"), "\n")
cat("Total batches planned:", total_batches, "\n")
cat("Include offset:", include_offset, "\n")
cat("Custom gene list:", ifelse(use_custom_genes, custom_gene_list, "None"), "\n")
cat("\n")

# Initialize timing
start_time <- Sys.time()

# Step 1: Load Seurat object
cat("Step 1: Loading Seurat object...\n")
if(grepl("\\.qs$", seurat_file, ignore.case = TRUE)) {
  seurat_obj <- qread(seurat_file)
  seurat_obj <- UpdateSeuratObject(seurat_obj)
  cat("  Loaded .qs file\n")
} else {
  seurat_obj <- readRDS(seurat_file)
  seurat_obj <- UpdateSeuratObject(seurat_obj)
  cat("  Loaded .rds file\n")
}
cat("  Total cells:", ncol(seurat_obj), "\n")
cat("  Total genes:", nrow(seurat_obj), "\n")

# Step 1b: Stratification subsetting (before comparison-level filtering)
cat("\nStep 1b: Stratification...\n")
if (!is.null(strat_variable) && strat_variable != "" && strat_level != "all") {
  if (!(strat_variable %in% colnames(seurat_obj@meta.data))) {
    stop(paste("Stratification column", strat_variable, "not found in metadata"))
  }
  cells_strat <- seurat_obj@meta.data[[strat_variable]] == strat_level
  n_na <- sum(is.na(cells_strat))
  cells_strat[is.na(cells_strat)] <- FALSE
  if (n_na > 0) {
    cat("  Dropping", n_na, "cells with NA in", strat_variable, "\n")
  }
  if (sum(cells_strat) == 0) {
    stop(paste("No cells found for stratum:", strat_variable, "==", strat_level))
  }
  seurat_obj <- subset(seurat_obj, cells = colnames(seurat_obj)[cells_strat])
  cat("  Stratifying by:", strat_variable, "==", strat_level, "\n")
  cat("  Cells after stratification:", ncol(seurat_obj), "\n")
} else {
  cat("  No stratification — using all cells\n")
}

# Step 2: Parse comparison and filter cells
cat("\nStep 2: Filtering cells for comparison...\n")
comparison_levels <- strsplit(comparison, "__")[[1]]
level1 <- comparison_levels[1]
level2 <- comparison_levels[2]
cat("  Comparing:", level1, "vs", level2, "\n")

# Filter cells for the specific comparison
cells_to_keep <- seurat_obj@meta.data[[target_variable]] %in% c(level1, level2)
if(sum(cells_to_keep) == 0) {
  stop(paste("No cells found for levels:", level1, "and", level2))
}

seurat_filtered <- subset(seurat_obj, cells = colnames(seurat_obj)[cells_to_keep])
cat("  Cells after filtering:", ncol(seurat_filtered), "\n")

# Step 3: Prepare metadata with proper factor levels
cat("\nStep 3: Preparing metadata...\n")
metadata <- seurat_filtered@meta.data

# Set factor levels for comparison - order matters for NEBULA interpretation
if(has_baseline && (level2 == baseline_level || level1 == baseline_level)) {
  if(level2 == baseline_level) {
    # level1 is compared to baseline (reference)
    metadata$comparison_group <- factor(metadata[[target_variable]], levels = c(level2, level1))
    reference_level <- level2
    contrast_level <- level1
  } else {
    # level2 is compared to baseline (reference)
    metadata$comparison_group <- factor(metadata[[target_variable]], levels = c(level1, level2))
    reference_level <- level1
    contrast_level <- level2
  }
  cat("  Baseline comparison: contrast =", contrast_level, ", reference =", reference_level, "\n")
} else {
  # No baseline - use alphabetical order for consistency
  reference_level <- sort(c(level1, level2))[1]
  contrast_level <- sort(c(level1, level2))[2]
  metadata$comparison_group <- factor(metadata[[target_variable]], levels = c(reference_level, contrast_level))
  cat("  Non-baseline comparison: contrast =", contrast_level, ", reference =", reference_level, "\n")
}

# Check group counts
group_counts <- table(metadata$comparison_group)
cat("  Group counts:\n")
for(i in seq_along(group_counts)) {
  cat("    ", names(group_counts)[i], ":", group_counts[i], "cells\n")
}

# Check individuals by group
cat("  Individuals per group:\n")
individuals_per_group <- tapply(metadata[[id_column]], metadata$comparison_group, function(x) length(unique(x[!is.na(x)])))
for(i in seq_along(individuals_per_group)) {
  cat("    ", names(individuals_per_group)[i], ":", individuals_per_group[i], "individuals\n")
}

if(any(group_counts < 10)) {
  stop("Not enough cells in one or both groups (minimum 10 required)")
}

# Check for required columns
if(!(id_column %in% colnames(metadata))) {
  stop(paste("ID column", id_column, "not found in metadata"))
}

if(include_offset && !(offset_column %in% colnames(metadata))) {
  stop(paste("Offset column", offset_column, "not found in metadata"))
}

# Check covariates
available_covariates <- covariates[covariates %in% colnames(metadata)]
missing_covariates <- setdiff(covariates, available_covariates)
if(length(missing_covariates) > 0) {
  stop("Covariates not found in metadata: ", paste(missing_covariates, collapse = ", "),
       ". Available columns: ", paste(colnames(metadata), collapse = ", "))
}
if(length(available_covariates) > 0) {
  cat("  Available covariates:", paste(available_covariates, collapse = ", "), "\n")
}

# Step 4: Extract count matrix
cat("\nStep 4: Extracting count matrix...\n")
count_matrix <- GetAssayData(seurat_filtered, assay = "RNA", layer = "counts")
cat("  Matrix dimensions:", nrow(count_matrix), "genes x", ncol(count_matrix), "cells\n")

# Clean up Seurat objects to free memory
rm(seurat_obj, seurat_filtered)
gc()

# Step 5: Handle gene filtering and custom gene lists
cat("\nStep 5: Processing gene list...\n")

if(use_custom_genes) {
  cat("  Loading custom gene list from:", custom_gene_list, "\n")
  
  if(grepl("\\.csv$", custom_gene_list, ignore.case = TRUE)) {
    # CSV format
    gene_list_df <- read.csv(custom_gene_list, stringsAsFactors = FALSE)
    if(ncol(gene_list_df) == 1) {
      custom_genes <- gene_list_df[, 1]
    } else {
      # If multiple columns, take the first one
      custom_genes <- gene_list_df[, 1]
      cat("    Multiple columns detected, using first column\n")
    }
  } else {
    # TXT format - assume one gene per line
    custom_genes <- readLines(custom_gene_list)
  }
  
  # Clean gene list
  custom_genes <- trimws(custom_genes[custom_genes != ""])
  cat("    Genes in custom list:", length(custom_genes), "\n")
  
  # Keep the matrix genes that are in the custom list, in matrix order
  genes_in_matrix <- rownames(count_matrix)[rownames(count_matrix) %in% custom_genes]
  genes_missing <- setdiff(custom_genes, rownames(count_matrix))
  
  cat("    Genes found in matrix:", length(genes_in_matrix), "\n")
  cat("    Genes missing from matrix:", length(genes_missing), "\n")
  
  if(length(genes_missing) > 0 && length(genes_missing) <= 20) {
    cat("    Missing genes:", paste(genes_missing, collapse = ", "), "\n")
  } else if(length(genes_missing) > 20) {
    cat("    First 20 missing genes:", paste(head(genes_missing, 20), collapse = ", "), "\n")
  }
  
  if(length(genes_in_matrix) == 0) {
    stop("No custom genes found in the count matrix!")
  }
  
  # Now apply filtering to the custom genes if min_cells/min_expression are set
  if(min_cells > 0 || min_expression > 0) {
    cat("  Applying expression filters to custom genes...\n")
    # Subset matrix to custom genes first
    count_matrix_custom <- count_matrix[genes_in_matrix, , drop = FALSE]
    
    # Apply filtering
    gene_counts <- rowSums(count_matrix_custom > min_expression)
    genes_to_keep_mask <- gene_counts >= min_cells
    genes_to_test <- rownames(count_matrix_custom)[genes_to_keep_mask]
    
    cat("    Custom genes after filtering:", length(genes_to_test), "\n")
    cat("    Genes removed by filter:", sum(!genes_to_keep_mask), "\n")
  } else {
    genes_to_test <- genes_in_matrix
    cat("    No expression filtering applied\n")
  }
  
} else {
  # No custom gene list - use all genes with filtering
  cat("  Using all genes with expression filtering...\n")
  cat("    Min cells:", min_cells, "\n")
  cat("    Min expression:", min_expression, "\n")
  
  gene_counts <- rowSums(count_matrix > min_expression)
  genes_to_keep_mask <- gene_counts >= min_cells
  genes_to_test <- rownames(count_matrix)[genes_to_keep_mask]
  
  cat("    Genes before filtering:", nrow(count_matrix), "\n")
  cat("    Genes after filtering:", length(genes_to_test), "\n")
  cat("    Genes removed:", sum(!genes_to_keep_mask), "\n")
}

if(length(genes_to_test) == 0) {
  stop("No genes passed the filtering criteria!")
}

# Step 6: Prepare design matrix
cat("\nStep 6: Preparing design matrix...\n")

# Filter out covariates with zero variance (e.g., the stratification variable itself)
filtered_covariates <- c()
for(cov in available_covariates) {
  unique_vals <- unique(metadata[[cov]])
  # Ignore NAs when counting unique values
  unique_vals <- unique_vals[!is.na(unique_vals)]
  if(length(unique_vals) > 1) {
    filtered_covariates <- c(filtered_covariates, cov)
  } else {
    cat("  Dropping covariate with zero variance:", cov, "\n")
  }
}
available_covariates <- filtered_covariates

# Compute covariate summaries per group
cat("  Computing covariate summaries...\n")
covariate_summaries <- list()
for(cov in available_covariates) {
  cov_data <- metadata[[cov]]

  if(is.numeric(cov_data)) {
    # Numeric covariate: compute mean, sd, median per group
    summary_stats <- tapply(cov_data, metadata$comparison_group, function(x) {
      c(Mean = mean(x, na.rm=TRUE), SD = sd(x, na.rm=TRUE), Median = median(x, na.rm=TRUE))
    })
    covariate_summaries[[cov]] <- summary_stats
  } else {
    # Categorical covariate: compute counts per group
    summary_counts <- table(metadata[[cov]], metadata$comparison_group, useNA = "ifany")
    covariate_summaries[[cov]] <- summary_counts
  }
}

# Parse interaction term (if any) into atomic variables and validate.
# The literal token "comparison_group" (or the user's target_variable name)
# is normalized to the formula-side "comparison_group" symbol.
interaction_vars <- character(0)
if(has_interaction) {
  raw_atoms <- strsplit(interaction, ":", fixed = TRUE)[[1]]
  raw_atoms <- trimws(raw_atoms)
  raw_atoms <- raw_atoms[raw_atoms != ""]
  if(length(raw_atoms) < 2) {
    stop(paste0("Interaction term must include at least two variables joined by ':'. Got: '", interaction, "'"))
  }
  interaction_vars <- vapply(raw_atoms, function(v) {
    if(v == "comparison_group" || v == target_variable) "comparison_group" else v
  }, character(1))
  if(any(duplicated(interaction_vars))) {
    stop(paste0("Interaction term contains duplicated variables: '", interaction, "'"))
  }

  # Each non-contrast atom must exist in metadata, vary in this subset, and be
  # present as a main effect (append to covariates if missing — marginality).
  for(v in setdiff(interaction_vars, "comparison_group")) {
    if(!(v %in% colnames(metadata))) {
      stop(paste0("Interaction variable '", v, "' not found in metadata"))
    }
    uvals <- unique(metadata[[v]])
    uvals <- uvals[!is.na(uvals)]
    if(length(uvals) < 2) {
      stop(paste0("Interaction variable '", v, "' is constant in this data subset (stratum/comparison filter) — interaction cannot be estimated"))
    }
    if(!(v %in% available_covariates)) {
      available_covariates <- c(available_covariates, v)
      cat("  Adding interaction variable to covariates for marginality:", v, "\n")
    }
  }
  cat("  Interaction variables (normalized):", paste(interaction_vars, collapse = ", "), "\n")
}

# Create formula
if(has_interaction) {
  # Expand interaction atoms with '*' so all main effects and lower-order
  # interactions are included (principle of marginality). Remaining covariates
  # stay as additive terms.
  non_interaction_covs <- setdiff(available_covariates, interaction_vars)
  interaction_chunk <- paste(interaction_vars, collapse = " * ")
  if("comparison_group" %in% interaction_vars) {
    rhs_terms <- c(interaction_chunk, non_interaction_covs)
  } else {
    # Interaction doesn't involve the contrast — always keep comparison_group as
    # the primary main effect.
    rhs_terms <- c("comparison_group", interaction_chunk, non_interaction_covs)
  }
  formula_str <- as.formula(paste("~", paste(rhs_terms, collapse = " + ")))
} else if(length(available_covariates) > 0) {
  formula_str <- as.formula(paste("~ comparison_group +", paste(available_covariates, collapse = " + ")))
} else {
  formula_str <- as.formula("~ comparison_group")
}
cat("  Model formula:", paste(deparse(formula_str), collapse = " "), "\n")

# Drop cells with NA in any model variable BEFORE building the design matrix.
# model.matrix() silently na.omit()s these rows, which would otherwise leave the
# design matrix with fewer rows than the count matrix has columns and make NEBULA
# abort with a dimension-mismatch error. We apply the same drop to metadata AND
# count_matrix so they stay row-aligned, and re-derive the offset afterwards.
model_vars <- unique(c("comparison_group", available_covariates, id_column,
                       if(include_offset) offset_column))
complete_mask <- stats::complete.cases(metadata[, model_vars, drop = FALSE])
n_dropped <- sum(!complete_mask)
if(n_dropped > 0) {
  cat("  Dropping", n_dropped, "cells with NA in model variables (",
      paste(model_vars, collapse = ", "), ")\n")
  metadata <- metadata[complete_mask, , drop = FALSE]
  count_matrix <- count_matrix[, complete_mask, drop = FALSE]
  metadata$comparison_group <- droplevels(metadata$comparison_group)

  # Re-check group sizes after dropping — a covariate's NAs could empty a group.
  group_counts <- table(metadata$comparison_group)
  if(any(group_counts < 10)) {
    stop("Not enough cells in one or both groups after dropping NA-covariate cells (minimum 10 required)")
  }
  cat("  Cells remaining after NA drop:", nrow(metadata), "\n")
} else {
  cat("  No cells dropped (no NA in model variables)\n")
}

# Create predictor matrix
pred_data <- metadata[, unique(c("comparison_group", available_covariates)), drop = FALSE]
design_matrix <- model.matrix(formula_str, data = pred_data)
cat("  Design matrix dimensions:", nrow(design_matrix), "x", ncol(design_matrix), "\n")
cat("  Design matrix columns:", paste(colnames(design_matrix), collapse = ", "), "\n")

# Step 7: Prepare offset values if needed
cat("\nStep 7: Preparing offset...\n")
if(include_offset) {
  offset_values <- metadata[[offset_column]]
  cat("  Using offset from column:", offset_column, "\n")
  cat("  Offset range:", min(offset_values), "-", max(offset_values), "\n")
} else {
  offset_values <- NULL
  cat("  No offset will be used\n")
}

# Step 8: Create and save batch-specific data files
cat("\nStep 8: Creating batch-specific data files...\n")

# Get the base path for preprocessed files (without the .qs extension)
base_path <- gsub("\\.qs$", "", preprocessed_file)
batch_info_summary <- list()

if(total_batches > 1) {
  # Create roughly equal batches
  genes_per_batch <- ceiling(length(genes_to_test) / total_batches)
  
  for(batch_num in 1:total_batches) {
    start_idx <- (batch_num - 1) * genes_per_batch + 1
    end_idx <- min(batch_num * genes_per_batch, length(genes_to_test))
    
    if(start_idx <= length(genes_to_test)) {
      batch_genes <- genes_to_test[start_idx:end_idx]
      
      # Extract count matrix for this batch only

      print(head(rownames(count_matrix)))

      count_matrix_batch <- count_matrix[which(rownames(count_matrix) %in% batch_genes), , drop = FALSE]
      cat("Dims for batch matrix:", nrow(count_matrix_batch), ncol(count_matrix_batch), "\n")
      
      # Create batch-specific data object
      batch_data <- list(
        # Data matrices - only for this batch's genes
        count_matrix = count_matrix_batch,
        metadata = metadata,
        design_matrix = design_matrix,

        # Batch information
        batch_number = batch_num,
        batch_genes = batch_genes,
        total_batches = total_batches,

        # Parameters for NEBULA
        id_column = id_column,
        offset_values = offset_values,
        comparison_group_levels = levels(metadata$comparison_group),
        contrast_level = contrast_level,
        reference_level = reference_level,

        # Model settings
        formula = formula_str,
        covariates = available_covariates,
        interaction_term = ifelse(has_interaction, interaction, ""),
        interaction_vars = interaction_vars
      )
      
      # Save batch-specific file
      batch_file <- paste0(base_path, "_batch_", batch_num, ".qs")
      qsave(batch_data, batch_file, preset = "high", nthreads = 4)
      
      cat("  Batch", batch_num, ":", length(batch_genes), "genes saved to", basename(batch_file), "\n")
      
      # Store info for summary
      batch_info_summary[[batch_num]] <- list(
        batch_number = batch_num,
        n_genes = length(batch_genes),
        gene_indices = c(start_idx, end_idx),
        file_path = batch_file
      )
      
    } else {
      # Empty batch (can happen if total_batches > number of genes)
      batch_data <- list(
        count_matrix = Matrix(nrow = 0, ncol = ncol(count_matrix), sparse = TRUE),
        metadata = metadata,
        design_matrix = design_matrix,
        batch_number = batch_num,
        batch_genes = character(0),
        total_batches = total_batches,
        id_column = id_column,
        offset_values = offset_values,
        comparison_group_levels = levels(metadata$comparison_group),
        contrast_level = contrast_level,
        reference_level = reference_level,
        formula = formula_str,
        covariates = available_covariates,
        interaction_term = ifelse(has_interaction, interaction, ""),
        interaction_vars = interaction_vars
      )
      
      batch_file <- paste0(base_path, "_batch_", batch_num, ".qs")
      qsave(batch_data, batch_file, preset = "high", nthreads = 4)
      
      cat("  Batch", batch_num, ": 0 genes (empty batch) saved to", basename(batch_file), "\n")
      
      batch_info_summary[[batch_num]] <- list(
        batch_number = batch_num,
        n_genes = 0,
        gene_indices = c(NA, NA),
        file_path = batch_file
      )
    }
  }
} else {
  # Single batch mode - save all genes in one file
  batch_data <- list(
    count_matrix = count_matrix[which(rownames(count_matrix) %in% genes_to_test), , drop = FALSE],
    metadata = metadata,
    design_matrix = design_matrix,
    batch_number = 1,
    batch_genes = genes_to_test,
    total_batches = 1,
    id_column = id_column,
    offset_values = offset_values,
    comparison_group_levels = levels(metadata$comparison_group),
    contrast_level = contrast_level,
    reference_level = reference_level,
    formula = formula_str,
    covariates = available_covariates,
    interaction_term = ifelse(has_interaction, interaction, ""),
    interaction_vars = interaction_vars
  )
  
  # For single batch, use the original filename
  qsave(batch_data, preprocessed_file, preset = "high", nthreads = 4)
  
  cat("  Single batch:", length(genes_to_test), "genes saved to", basename(preprocessed_file), "\n")
  
  batch_info_summary[[1]] <- list(
    batch_number = 1,
    n_genes = length(genes_to_test),
    gene_indices = c(1, length(genes_to_test)),
    file_path = preprocessed_file
  )
}

# Clean up large objects
rm(count_matrix)
gc()

# Step 9: Create master info file with batch summary
cat("\nStep 9: Creating master info file...\n")

master_info <- list(
  preprocessing_info = list(
    cell_type = cell_type,
    comparison = comparison,
    total_cells = ncol(metadata),
    total_genes_tested = length(genes_to_test),
    total_batches = total_batches,
    custom_gene_list_used = use_custom_genes,
    filtering_applied = list(
      min_cells = min_cells,
      min_expression = min_expression
    ),
    preprocessing_date = Sys.time(),
    preprocessing_duration = difftime(Sys.time(), start_time, units = "secs")
  ),
  batch_info = batch_info_summary,
  group_counts = as.list(group_counts),
  individuals_per_group = as.list(individuals_per_group),
  covariate_summaries = covariate_summaries
)

# Save master info file (this will be the main preprocessed_data file when batches > 1)
if(total_batches > 1) {
  qsave(master_info, preprocessed_file, preset = "high", nthreads = 4)
  cat("  Master info saved to:", basename(preprocessed_file), "\n")
}

# Step 10: Create summary report
cat("\nStep 10: Creating summary report...\n")

summary_lines <- c(
  "NEBULA Preprocessing Summary",
  paste(rep("=", 50), collapse = ""),
  "",
  "Cell Type and Comparison:",
  paste("  Cell type:", cell_type),
  paste("  Comparison:", comparison),
  paste("  Stratum:", ifelse(strat_level == "all", "all (unstratified)",
                             paste(strat_variable, "==", strat_level))),
  paste("  Contrast level:", contrast_level),
  paste("  Reference level:", reference_level),
  "",
  "Data dimensions:",
  paste("  Total cells:", ncol(metadata)),
  paste("  Total genes to test:", length(genes_to_test)),
  "",
  "Cell counts by group:",
  paste("  ", names(group_counts)[1], ":", group_counts[1]),
  paste("  ", names(group_counts)[2], ":", group_counts[2]),
  "",
  "Individual counts by group:",
  paste("  ", names(individuals_per_group)[1], ":", individuals_per_group[1]),
  paste("  ", names(individuals_per_group)[2], ":", individuals_per_group[2]),
  "",
  "Gene selection:",
  ifelse(use_custom_genes,
    paste("  Custom gene list used:", custom_gene_list),
    "  All genes used (no custom list)"
  ),
  paste("  Filtering - min cells:", min_cells),
  paste("  Filtering - min expression:", min_expression),
  "",
  "Batch information:",
  paste("  Total batches:", total_batches)
)

# Add batch details
for(i in 1:total_batches) {
  batch_info <- batch_info_summary[[i]]
  if(!is.null(batch_info)) {
    summary_lines <- c(summary_lines,
      paste("  Batch", i, ":", batch_info$n_genes, "genes",
            ifelse(!is.na(batch_info$gene_indices[1]),
                   paste0("(indices ", batch_info$gene_indices[1], "-", batch_info$gene_indices[2], ")"),
                   "(empty)"))
    )
  }
}

summary_lines <- c(summary_lines,
  "",
  "Output files created:",
  ifelse(total_batches > 1,
    paste("  Master info:", basename(preprocessed_file)),
    paste("  Data file:", basename(preprocessed_file))
  )
)

if(total_batches > 1) {
  for(i in 1:total_batches) {
    summary_lines <- c(summary_lines,
      paste("  Batch", i, "data:", basename(batch_info_summary[[i]]$file_path))
    )
  }
}

summary_lines <- c(summary_lines,
  "",
  "Model information:",
  paste("  Formula:", deparse(formula_str)),
  paste("  Covariates:", ifelse(length(available_covariates) > 0,
    paste(available_covariates, collapse = ", "),
    "None")),
  paste("  Interaction:", ifelse(has_interaction, interaction, "None"))
)

if(length(available_covariates) > 0) {
  summary_lines <- c(summary_lines, "  Covariate summaries by group:")
  for(cov in available_covariates) {
    summary_lines <- c(summary_lines, paste("    -", cov, ":"))
    if(is.numeric(metadata[[cov]])) {
      stats <- covariate_summaries[[cov]]
      for(grp in names(stats)) {
        if(!is.null(stats[[grp]])) {
          summary_lines <- c(summary_lines,
            paste0("      ", grp, " -> Mean: ", round(stats[[grp]]["Mean"], 3),
                   ", SD: ", round(stats[[grp]]["SD"], 3),
                   ", Median: ", round(stats[[grp]]["Median"], 3)))
        }
      }
    } else {
      counts <- covariate_summaries[[cov]]
      for(grp in colnames(counts)) {
        grp_counts <- counts[, grp]
        summary_lines <- c(summary_lines, paste0("      ", grp, " -> ",
          paste(names(grp_counts), grp_counts, sep = ": ", collapse = ", ")))
      }
    }
  }
}

summary_lines <- c(summary_lines,
  paste("  Include offset:", include_offset),
  ifelse(include_offset, paste("  Offset column:", offset_column), ""),
  "",
  "Processing time:",
  paste("  Start time:", format(start_time, "%Y-%m-%d %H:%M:%S")),
  paste("  End time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste("  Duration:", round(difftime(Sys.time(), start_time, units = "secs"), 2), "seconds"),
  "",
  paste(rep("=", 50), collapse = "")
)

writeLines(summary_lines, summary_file)
cat("  Summary saved to:", summary_file, "\n")

# Final summary
cat("\n=== Preprocessing Complete ===\n")
cat("Total time:", round(difftime(Sys.time(), start_time, units = "mins"), 2), "minutes\n")
if(total_batches > 1) {
  cat("Created", total_batches, "batch-specific data files\n")
} else {
  cat("Created single data file\n")
}
cat("Ready for NEBULA batch analysis\n")

# Close log files
sink()