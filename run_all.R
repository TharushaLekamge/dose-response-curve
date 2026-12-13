# Run every analysis in order (works on Windows/macOS/Linux).
#   Rscript run_all.R        or, in RStudio: open this file and click Source
args <- commandArgs(FALSE)
f <- sub("^--file=", "", grep("^--file=", args, value = TRUE)[1])
root <- if (!is.na(f)) dirname(normalizePath(f)) else getwd()
steps <- c("01_percent_viability", "02_replicate_stats", "03_dose_response_fits", "04_ic50_ci",
           "05_selectivity_index", "06_comparisons", "07_plots", "08_inhibition_curves")
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
for (d in steps) {
  cat("== ", d, "\n")
  st <- system2(rscript, shQuote(file.path(root, d, "run.R")))
  if (st != 0) stop("Step failed: ", d, call. = FALSE)
}
cat("Done. Results are in: ", file.path(root, "outputs"), "\n")
