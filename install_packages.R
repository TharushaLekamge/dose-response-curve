# One-time setup: installs the R packages the analysis needs.
pkgs <- c("readxl", "dplyr", "tidyr", "drc", "ggplot2")
missing <- setdiff(pkgs, rownames(installed.packages()))
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org") else message("All packages already installed.")
