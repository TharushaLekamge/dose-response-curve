# =============================================================================
# Analysis 1: percent viability
#   viability = signal / reference * 100   (per compound x cell line)
# =============================================================================

# ---- Setup: locate and load the shared helpers ------------------------------
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_path)), "..", "R", "script_root.R"))


# ---- Step 1: read the sheet and calculate % viability for every well --------
viability_result <- add_viability(read_long())

viability_per_well <- viability_result$data |>
  arrange(compound, cell_line, desc(conc), replicate)


# ---- Step 2: save the per-well viability and the references used ------------
write_out(viability_per_well,    "01", "viability_per_well")
write_out(viability_result$refs, "01", "normalisation_references")

message("Rows: ", nrow(viability_result$data),
        "; blocks without a 0 ug/ml control use the mean of the ",
        N_LOW_REF, " lowest concentrations as 100%.")
