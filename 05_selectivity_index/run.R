# Analysis 5: selectivity index. SI = IC50(normal) / IC50(KAIMRC1 cancer). Primary normal comparator: MCF-10A; secondary: Vero.
.f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(.f)), "..", "R", "script_root.R"))

ic <- ic50_table()
si_one <- function(compound, normal) {
  n <- ic[ic$compound == compound & ic$cell_line == normal, ]
  k <- ic[ic$compound == compound & ic$cell_line == "KAIMRC1", ]
  out <- tibble(compound = compound, normal_cell_line = normal,
                ic50_normal = n$ic50, ic50_normal_status = n$status, max_conc_normal = n$max_conc,
                ic50_cancer = k$ic50, ic50_cancer_status = k$status,
                SI = NA_real_, SI_lower95 = NA_real_, SI_upper95 = NA_real_, SI_type = NA_character_)
  if (k$status != "estimated") { out$SI_type <- "not computable (KAIMRC1 IC50 not estimated)"; return(out) }
  if (n$status == "estimated") {
    out$SI <- n$ic50 / k$ic50; out$SI_type <- "ratio"
    se <- sqrt((n$se / n$ic50)^2 + (k$se / k$ic50)^2)        # delta method on log scale, independent curves
    if (is.finite(se)) { out$SI_lower95 <- out$SI * exp(-1.96 * se); out$SI_upper95 <- out$SI * exp(1.96 * se) }
  } else if (n$status == "> max tested") {
    out$SI <- n$max_conc / k$ic50; out$SI_type <- "lower bound (normal-cell IC50 > max tested conc)"
  }
  out
}
res <- bind_rows(lapply(COMPOUND_ORDER, function(cp) bind_rows(si_one(cp, "MCF-10A"), si_one(cp, "Vero"))))
write_out(res, "05", "selectivity_index")
print(as.data.frame(res |> transmute(compound, normal_cell_line, SI = signif(SI, 3),
      lo = signif(SI_lower95, 3), hi = signif(SI_upper95, 3), SI_type)))
