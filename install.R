# install.R
# Installs the R packages needed to run the MRMM experiments in this repository.
# Usage (from the repository root):  Rscript install.R
#
# Tested with R >= 4.1. Some packages need system libraries (see notes at the end).

options(repos = c(CRAN = "https://cloud.r-project.org"))

# Packages used by the sampler (mrmm/) and by the experiment scripts (experiments/)
required <- c(
  # sampler
  "mvtnorm", "MCMCpack", "coda", "abind", "pbapply", "proxy",
  # empirical Bayes rules for the thinning radius
  "rarefun",            # provides kneedle(), used by the k-means rule
  # experiment scripts, tables and figures
  "sn", "caret", "MASS", "knitr", "rmarkdown", "kableExtra",
  "ggplot2", "patchwork", "cowplot", "scales", "dplyr", "tidyr", "reshape2",
  "RColorBrewer", "viridis", "magick",
  # Chicago map
  "sf"
)

# Only needed for the torus (protein) example in the supplementary material
optional <- c("circular", "matrixStats", "ClusTorus")

install_if_missing <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    message("Installing: ", paste(missing, collapse = ", "))
    install.packages(missing)
  }
  invisible(missing)
}

install_if_missing(required)
try(install_if_missing(optional), silent = TRUE)

# Check that every required package now loads
ok <- vapply(required, requireNamespace, logical(1), quietly = TRUE)
if (!all(ok)) {
  stop("These packages failed to install: ", paste(required[!ok], collapse = ", "),
       "\nSee the notes at the end of install.R for system requirements.")
}
opt_ok <- vapply(optional, requireNamespace, logical(1), quietly = TRUE)
if (!all(opt_ok)) {
  message("Optional packages not installed (only needed for the torus example): ",
          paste(optional[!opt_ok], collapse = ", "))
}

message("All required packages are installed.")
print(sessionInfo())

# Notes on system requirements
# - sf needs GDAL, GEOS and PROJ. On macOS and Windows the CRAN binaries include
#   them. On Ubuntu/Debian:  sudo apt install libgdal-dev libgeos-dev libproj-dev libudunits2-dev
# - magick needs ImageMagick. On Ubuntu/Debian:  sudo apt install libmagick++-dev
# - Knitting the .Rmd files also needs pandoc (bundled with RStudio).
