# Analysis 6: comparisons across compounds and across cell lines
.f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(.f)), "..", "R", "script_root.R"))

v <- load_viability(); ic <- ic50_table()

# (a) IC50 ratios between every pair of compounds within each cell line (log-scale delta method, Holm-adjusted)
est <- ic |> filter(status == "estimated", is.finite(se))
pairs <- bind_rows(lapply(CELLS, function(cl) {
  e <- est |> filter(cell_line == cl)
  if (nrow(e) < 2) return(NULL)
  idx <- combn(nrow(e), 2)
  bind_rows(lapply(seq_len(ncol(idx)), function(j) {
    a <- e[idx[1, j], ]; b <- e[idx[2, j], ]
    lr <- log(a$ic50 / b$ic50); se <- sqrt((a$se / a$ic50)^2 + (b$se / b$ic50)^2)
    tibble(cell_line = cl, compound_a = as.character(a$compound), compound_b = as.character(b$compound),
           ic50_a = a$ic50, ic50_b = b$ic50, ratio_a_over_b = exp(lr),
           lower95 = exp(lr - 1.96 * se), upper95 = exp(lr + 1.96 * se),
           z = lr / se, p_value = 2 * pnorm(-abs(lr / se)))
  }))
})) |> group_by(cell_line) |> mutate(p_holm = p.adjust(p_value, "holm")) |> ungroup()
write_out(pairs, "06", "ic50_pairwise_compounds")

# (b) cell-line sensitivity within each compound
anova_rows <- list(); tukey_rows <- list(); ess_rows <- list()
for (cp in COMPOUND_ORDER) {
  d <- v |> filter(compound == cp) |> mutate(step = factor(dilution_step))
  fit <- aov(viability ~ cell_line * step, data = d)
  a <- summary(fit)[[1]]; rn <- trimws(rownames(a))
  anova_rows[[cp]] <- tibble(compound = cp, term = rn, df = a$Df, sum_sq = a$`Sum Sq`,
                             F = a$`F value`, p_value = a$`Pr(>F)`)
  tk <- TukeyHSD(fit, "cell_line")$cell_line
  tukey_rows[[cp]] <- tibble(compound = cp, contrast = rownames(tk), diff_in_mean_viability = tk[, "diff"],
                             lower95 = tk[, "lwr"], upper95 = tk[, "upr"], p_adj = tk[, "p adj"])
  # extra-sum-of-squares F-test: one common curve vs separate curve per cell line
  ess_rows[[cp]] <- tryCatch({
    sep <- drm(viability ~ conc, curveid = cell_line, data = d, fct = LL.4())
    com <- drm(viability ~ conc, data = d, fct = LL.4())
    invisible(capture.output(t <- anova(com, sep)))
    tibble(compound = cp, F = t[2, "F value"], df_num = t[2, "Df"], df_den = df.residual(sep), p_value = t[2, "p value"])
  }, error = function(e) tibble(compound = cp, F = NA_real_, df_num = NA_real_, df_den = NA_real_, p_value = NA_real_))
}
write_out(bind_rows(anova_rows), "06", "anova_cellline_x_dose")
write_out(bind_rows(tukey_rows), "06", "tukey_cell_line_pairs")
write_out(bind_rows(ess_rows), "06", "curve_difference_F_test")

# (c) ranking table for the question "which fraction is best vs the drugs": model-free interpolated IC50
interp_ic50 <- function(d) {
  m <- d |> filter(conc > 0) |> group_by(conc) |> summarise(v = mean(viability), .groups = "drop") |> arrange(conc)
  k <- which(m$v <= 50)
  if (!length(k)) return(NA_real_)
  k <- min(k); if (k == 1) return(NA_real_)
  a <- m[k - 1, ]; b <- m[k, ]      # a: lower conc, viability > 50; b: next conc up, viability <= 50
  exp(log(a$conc) + (a$v - 50) / (a$v - b$v) * (log(b$conc) - log(a$conc)))
}
rank <- v |> group_by(compound, cell_line) |> group_modify(~ tibble(
  ic50_interpolated = interp_ic50(.x),
  viability_at_max_conc = mean(.x$viability[.x$conc == max(.x$conc)]),
  max_conc = max(.x$conc))) |> ungroup() |>
  left_join(ic |> dplyr::select(compound, cell_line, ic50_4PL = ic50, status), by = c("compound", "cell_line"))
write_out(rank, "06", "ic50_interpolated_vs_4PL")
print(as.data.frame(rank |> mutate(across(where(is.numeric), ~ signif(.x, 3)))))
