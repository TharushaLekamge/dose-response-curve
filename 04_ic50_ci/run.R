# =============================================================================
# Analysis 4: IC50 with 95% CI
#   absolute IC50 = concentration at 50% of control, plus the relative EC50
# =============================================================================

# ---- Setup: locate and load the shared helpers ------------------------------
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_path)), "..", "R", "script_root.R"))


# ---- Step 1: calculate IC50 and CI for every compound x cell line -----------
# ASSUMPTION [A18]: a 95% CI spanning more than 20-fold (upper/lower) is called
# 'poorly determined'; this cut-off is a convention, not a statistical test.
# Also flag very imprecise estimates (upper limit more than 20x the lower limit).
ic50_results <- ic50_table() |>
  mutate(ci_fold_width = upper95 / lower95,
         precision_note = ifelse(!is.na(ci_fold_width) & ci_fold_width > 20,
                                 "very wide CI (>20-fold): IC50 poorly determined",
                                 NA))


# ---- Step 2: save the full table and print a compact summary ----------------
write_out(ic50_results, "04", "ic50_with_ci")

ic50_summary_view <- ic50_results |>
  transmute(compound, cell_line, status,
            ic50    = signif(ic50, 3),
            lower95 = signif(lower95, 3),
            upper95 = signif(upper95, 3))

print(as.data.frame(ic50_summary_view))
