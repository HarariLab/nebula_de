#!/bin/bash
# setup_environment.sh
# Script to create conda environment and install NEBULA from GitHub

set -e  # Exit on any error

echo "=== Setting up NEBULA Pipeline Environment ==="

# Create conda environment
echo "Creating conda environment..."
conda env create -f workflow/envs/nebula_env.yaml

# Activate environment properly in bash script
echo "Activating environment..."
eval "$(conda shell.bash hook)"
conda activate nebula_de

# Verify R is from the conda environment
echo "Verifying R installation..."
which R
R --version | head -1

# Install NEBULA from GitHub
echo "Installing NEBULA package from GitHub..."
R --slave --no-restore --no-save << 'EOF'
# Check current library paths
cat("R library paths:\n")
cat(paste(.libPaths(), collapse = "\n"), "\n\n")

# Install NEBULA from GitHub
if (!require("nebula", quietly = TRUE)) {
  cat("Installing NEBULA from GitHub...\n")
  if (!require("devtools", quietly = TRUE)) {
    cat("Installing devtools first...\n")
    install.packages("devtools", repos = "https://cloud.r-project.org/")
  }
  cat("Now installing NEBULA...\n")
  devtools::install_github("lhe17/nebula", quiet = FALSE)
} else {
  cat("NEBULA is already installed\n")
}

# Test installation
cat("Testing NEBULA installation...\n")
library(nebula)
cat("NEBULA version:", as.character(packageVersion("nebula")), "\n")
cat("NEBULA installation successful!\n")
EOF

echo ""
echo "=== Environment setup complete! ==="
echo "To activate the environment, run:"
echo "  conda activate nebula_de"
echo ""
echo "To test the installation:"
echo "  R -e 'library(nebula); packageVersion(\"nebula\")'"