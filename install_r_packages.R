#!/usr/bin/env Rscript
# Install R packages required for Arm 1, coloc.susie, and cisMR-cML-DP sensitivity analyses
options(repos = c(
  MRCIEU = "https://mrcieu.r-universe.dev",
  CRAN   = "https://cloud.r-project.org"
))

pkgs <- c(
  "data.table",
  "dplyr",
  "purrr",
  "tibble",
  "ggplot2",
  "R.utils",
  "MendelianRandomization",
  "coloc",
  "susieR",
  "ieugwasr",
  "TwoSampleMR",
  "genetics.binaRies"
)

missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  install.packages(missing)
}
# Note: MRcML (for cisMR-cML-DP) can be installed via remotes::install_github("xue-hr/MRcML")
message("Core R packages installed. PLINK binary: ", genetics.binaRies::get_plink_binary())
