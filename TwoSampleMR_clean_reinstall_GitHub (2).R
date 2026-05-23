
############################################################
# Clean installation helper for TwoSampleMR on Windows
#
# Use this when R-universe CDN returns 403.
#
# IMPORTANT:
# 1. Run this in RStudio Console.
# 2. Do NOT run it in Windows CMD.
# 3. If GitHub rate limit occurs, create a GitHub Personal Access Token
#    and paste it into GITHUB_PAT below.
# 4. Source installation on Windows may require Rtools.
############################################################

rm(list = ls())

############################################################
# 0. Optional GitHub token
############################################################

# Paste your GitHub PAT between the quotes if GitHub rate limit occurs.
# Do not share this token with anyone.
GITHUB_PAT <- ""

if (nzchar(GITHUB_PAT)) {
  Sys.setenv(GITHUB_PAT = GITHUB_PAT)
}

cat("Current GITHUB_PAT set: ", nzchar(Sys.getenv("GITHUB_PAT")), "\n")

############################################################
# 1. Basic settings
############################################################

options(timeout = 1200)
options(download.file.method = "libcurl")
options(repos = c(CRAN = "https://cloud.r-project.org"))

cat("R version: ", R.version.string, "\n")
cat("Library paths:\n")
print(.libPaths())

############################################################
# 2. Clean failed install locks
############################################################

for (lib in .libPaths()) {
  locks <- list.files(lib, pattern = "^00LOCK", full.names = TRUE)
  if (length(locks) > 0) {
    cat("Removing lock folders in: ", lib, "\n")
    unlink(locks, recursive = TRUE, force = TRUE)
  }
}

############################################################
# 3. Remove partially installed MR packages
############################################################

pkgs_to_remove <- c(
  "TwoSampleMR", "ieugwasr", "MRPRESSO", "RadialMR", "MRMix"
)

for (p in pkgs_to_remove) {
  if (p %in% rownames(installed.packages())) {
    cat("Removing old package: ", p, "\n")
    try(remove.packages(p), silent = TRUE)
  }
}

############################################################
# 4. Install CRAN infrastructure packages
############################################################

cran_pkgs <- c(
  "remotes", "pkgbuild",
  "dplyr", "readr", "tidyr", "purrr", "stringr", "tibble",
  "ggplot2", "httr", "jsonlite", "curl", "openssl", "R6",
  "data.table", "plyr", "reshape2", "foreach", "doParallel",
  "Rcpp", "RcppArmadillo", "devtools"
)

install.packages(setdiff(cran_pkgs, rownames(installed.packages())))

############################################################
# 5. Check build tools
############################################################

library(pkgbuild)
cat("Checking build tools...\n")
print(pkgbuild::has_build_tools(debug = TRUE))

############################################################
# 6. Install from GitHub instead of R-universe
############################################################

library(remotes)

# Lower dependency mode avoids installing huge Suggests packages.
# If a dependency error occurs, rerun with dependencies = TRUE.
dep_mode <- c("Depends", "Imports", "LinkingTo")

cat("Installing ieugwasr from GitHub...\n")
remotes::install_github(
  "MRCIEU/ieugwasr",
  dependencies = dep_mode,
  upgrade = "never",
  force = TRUE
)

cat("Installing optional MR-PRESSO from GitHub...\n")
try(
  remotes::install_github(
    "rondolab/MR-PRESSO",
    dependencies = dep_mode,
    upgrade = "never",
    force = TRUE
  ),
  silent = TRUE
)

cat("Installing TwoSampleMR from GitHub...\n")
remotes::install_github(
  "MRCIEU/TwoSampleMR",
  dependencies = dep_mode,
  upgrade = "never",
  force = TRUE
)

############################################################
# 7. Test installation
############################################################

library(ieugwasr)
library(TwoSampleMR)

cat("ieugwasr version:\n")
print(packageVersion("ieugwasr"))

cat("TwoSampleMR version:\n")
print(packageVersion("TwoSampleMR"))

cat("Testing OpenGWAS metadata call...\n")
print(ieugwasr::gwasinfo("ieu-a-2"))

cat("Installation completed.\n")
