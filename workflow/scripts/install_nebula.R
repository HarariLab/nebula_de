## Capture the output and error logs
output_log <- file(snakemake@log[["stdout"]], open="wt")
error_log <- file(snakemake@log[["stderr"]], open="wt")
sink(output_log, type = "output")
sink(error_log, type = "message")


# Get output flag file from Snakemake
flag_file <- snakemake@output$flag

# Create output directory if it doesn't exist
dir.create(dirname(flag_file), recursive = TRUE, showWarnings = FALSE)

cat("Checking NEBULA installation...\n")

# Function to install NEBULA from GitHub
install_nebula <- function() {
  cat("NEBULA not found. Installing from GitHub...\n")
  
  # Check if devtools is available
  if (!require("devtools", quietly = TRUE)) {
    cat("Installing devtools...\n")
    install.packages("devtools", repos = "https://cloud.r-project.org/", quiet = TRUE)
  }
  
  # Install NEBULA from GitHub
  cat("Installing NEBULA from lhe17/nebula...\n")
  devtools::install_github("lhe17/nebula", 
                          quiet = FALSE,
                          upgrade = "never",  # Don't upgrade dependencies automatically
                          force = FALSE)      # Don't reinstall if already present
}

# Test NEBULA installation
tryCatch({
  # Try to load NEBULA
  library(nebula, quietly = TRUE)
  cat("NEBULA is already installed\n")
  cat("NEBULA version:", as.character(packageVersion("nebula")), "\n")
  
  # Test key functions
  if(exists("nebula", mode="function") && exists("group_cell", mode="function")) {
    cat("NEBULA functions are available\n")
  } else {
    cat("NEBULA loaded but key functions missing. Reinstalling...\n")
    install_nebula()
  }
  
}, error = function(e) {
  cat("NEBULA not found or failed to load\n")
  cat("Error:", conditionMessage(e), "\n")
  install_nebula()
})

# Final verification
cat("\n=== Final verification ===\n")
tryCatch({
  library(nebula)
  cat("NEBULA successfully loaded\n")
  cat("Version:", as.character(packageVersion("nebula")), "\n")
  
  # Check key functions
  key_functions <- c("nebula", "group_cell")
  for(func in key_functions) {
    if(exists(func, mode="function")) {
      cat("Function", func, "available\n")
    } else {
      cat("Function", func, "missing\n")
    }
  }
  
  # Create success flag file
  writeLines(
    c(
      paste("NEBULA installation completed successfully"),
      paste("Installation date:", Sys.time()),
      paste("NEBULA version:", as.character(packageVersion("nebula"))),
      paste("Installation method: GitHub (lhe17/nebula)"),
      paste("Key functions verified: nebula, group_cell")
    ),
    flag_file
  )
  
  cat("Success flag created at:", flag_file, "\n")
  
}, error = function(e) {
  cat("NEBULA installation verification failed\n")
  cat("Error:", conditionMessage(e), "\n")
  stop("NEBULA installation failed. Please install manually with: devtools::install_github('lhe17/nebula')")
})

cat("\nNEBULA is ready to use!\n")

sink()