# Analysis 4: IC50 with 95% CI (absolute: conc at 50% of control) plus relative EC50
.f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(.f)), "..", "R", "script_root.R"))

tab <- ic50_table() |> mutate(ci_fold_width = upper95 / lower95,
  precision_note = ifelse(!is.na(ci_fold_width) & ci_fold_width > 20, "very wide CI (>20-fold): IC50 poorly determined", NA))
write_out(tab, "04", "ic50_with_ci")
print(as.data.frame(tab |> transmute(compound, cell_line, status,
      ic50 = signif(ic50, 3), lower95 = signif(lower95, 3), upper95 = signif(upper95, 3))))
