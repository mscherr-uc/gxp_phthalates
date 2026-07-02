#!/usr/bin/env Rscript
################################################################################
# check_mash_requirements.R
# Check R version and required packages
################################################################################

cat("=== Checking R and Package Requirements ===\n\n")

# Check R version
r_version <- getRversion()
cat("R version:", as.character(r_version), "\n")

if (r_version < "4.0.0") {
  cat("WARNING: R version should be >= 4.0.0\n")
} else {
  cat("✓ R version OK\n")
}

cat("\n=== Checking Required Packages ===\n\n")

# List of required packages
required_packages <- c(
  "ashr",
  "mashr",
  "data.table",
  "dplyr",
  "doParallel",
  "RhpcBLASctl"
)

# Check each package
all_ok <- TRUE

for (pkg in required_packages) {
  cat("Checking", pkg, "... ")
  
  if (requireNamespace(pkg, quietly = TRUE)) {
    # Load package to get version
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
    version <- packageVersion(pkg)
    cat("✓ installed (version", as.character(version), ")\n")
  } else {
    cat("✗ NOT INSTALLED\n")
    all_ok <- FALSE
  }
}

cat("\n")

if (all_ok) {
  cat("=== All requirements met! ===\n")
  cat("Ready to run mash pipeline\n")
} else {
  cat("=== Missing packages ===\n")
  cat("Install missing packages with:\n")
  cat("R\n")
  cat("install.packages(c('data.table', 'dplyr', 'doParallel', 'RhpcBLASctl'))\n")
  cat("BiocManager::install(c('ashr', 'mashr'))\n")
  cat("q()\n")
}

cat("\n")
