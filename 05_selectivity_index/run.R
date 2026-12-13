# =============================================================================
# Analysis 5: selectivity index
#   SI = IC50(normal cell line) / IC50(KAIMRC1 cancer cell line)
#   Primary normal comparator: MCF-10A. Secondary: Vero.
#   SI > 1 means the compound is more potent against the cancer line.
# =============================================================================

# ---- Setup: locate and load the shared helpers ------------------------------
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_path)), "..", "R", "script_root.R"))


# ---- Step 1: get the IC50 of every compound x cell line ---------------------
ic50_results <- ic50_table()


# ---- Step 2: define the selectivity index for one compound / normal-line pair
selectivity_for_pair <- function(compound_name, normal_cell_line) {

  normal_row <- ic50_results[ic50_results$compound == compound_name &
                             ic50_results$cell_line == normal_cell_line, ]
  cancer_row <- ic50_results[ic50_results$compound == compound_name &
                             ic50_results$cell_line == "KAIMRC1", ]

  # Start with the inputs filled in and the SI columns empty
  result <- tibble(
    compound            = compound_name,
    normal_cell_line    = normal_cell_line,
    ic50_normal         = normal_row$ic50,
    ic50_normal_status  = normal_row$status,
    max_conc_normal     = normal_row$max_conc,
    ic50_cancer         = cancer_row$ic50,
    ic50_cancer_status  = cancer_row$status,
    SI                  = NA_real_,
    SI_lower95          = NA_real_,
    SI_upper95          = NA_real_,
    SI_type             = NA_character_
  )

  # Case A: no cancer-line IC50, so no SI can be calculated
  if (cancer_row$status != "estimated") {
    result$SI_type <- "not computable (KAIMRC1 IC50 not estimated)"
    return(result)
  }

  # Case B: both IC50s estimated -> ratio with a 95% CI
  if (normal_row$status == "estimated") {
    result$SI      <- normal_row$ic50 / cancer_row$ic50
    result$SI_type <- "ratio"

    # ASSUMPTION [A19]: the two IC50 estimates are independent (separate curves,
    # separate wells) and approximately log-normal, so a z-based 95% CI (1.96) is used.
    # Delta method on the log scale, treating the two curves as independent
    log_scale_se <- sqrt((normal_row$se / normal_row$ic50)^2 +
                         (cancer_row$se / cancer_row$ic50)^2)

    if (is.finite(log_scale_se)) {
      result$SI_lower95 <- result$SI * exp(-1.96 * log_scale_se)
      result$SI_upper95 <- result$SI * exp(+1.96 * log_scale_se)
    }

  # Case C: normal line never reached 50% -> SI is only a lower bound
  # ASSUMPTION [A20]: the true normal-cell IC50 is at least the highest tested dose, so
  # max_conc / cancer IC50 is the smallest SI consistent with the data (no CI given).
  } else if (normal_row$status == "> max tested") {
    result$SI      <- normal_row$max_conc / cancer_row$ic50
    result$SI_type <- "lower bound (normal-cell IC50 > max tested conc)"
  }

  result
}


# ---- Step 3: calculate SI for every compound against both normal lines ------
selectivity_rows <- lapply(COMPOUND_ORDER, function(compound_name) {
  bind_rows(selectivity_for_pair(compound_name, "MCF-10A"),
            selectivity_for_pair(compound_name, "Vero"))
})

selectivity_index <- bind_rows(selectivity_rows)


# ---- Step 4: save the table and print a compact summary ---------------------
write_out(selectivity_index, "05", "selectivity_index")

selectivity_summary_view <- selectivity_index |>
  transmute(compound, normal_cell_line,
            SI = signif(SI, 3),
            lo = signif(SI_lower95, 3),
            hi = signif(SI_upper95, 3),
            SI_type)

print(as.data.frame(selectivity_summary_view))
