# Analysis 1: percent viability = signal / reference * 100 (per compound x cell line)
.f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(.f)), "..", "R", "script_root.R"))

res <- add_viability(read_long())
write_out(res$data |> arrange(compound, cell_line, desc(conc), replicate), "01", "viability_per_well")
write_out(res$refs, "01", "normalisation_references")
message("Rows: ", nrow(res$data), "; blocks without a 0 ug/ml control use the mean of the ",
        N_LOW_REF, " lowest concentrations as 100%.")
