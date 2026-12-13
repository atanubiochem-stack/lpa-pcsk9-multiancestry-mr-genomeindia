#!/usr/bin/env Rscript
# Install R packages required for Arms 1A and 1B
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
  "ieugwasr",
  "TwoSampleMR",
  "genetics.binaRies"
)

missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  install.packages(missing)
}
message("All required R packages are installed. PLINK binary: ", genetics.binaRies::get_plink_binary())
