# =============================================================================
# Analysis 6: comparisons across compounds and across cell lines
#   (a) pairwise IC50 ratios between compounds, within each cell line
#   (b) cell-line differences within each compound (ANOVA, Tukey, curve F-test)
#   (c) model-free interpolated IC50 vs the 4-parameter fit
# =============================================================================

# ---- Setup: locate and load the shared helpers ------------------------------
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_path)), "..", "R", "script_root.R"))

viability_data <- load_viability()
ic50_results   <- ic50_table()


# =============================================================================
# (a) IC50 ratios between every pair of compounds within each cell line
#     Log-scale delta method; p-values Holm-adjusted within each cell line.
# =============================================================================

# ASSUMPTION [A21]: IC50s from different curves are independent and log-normal, so the
# log-ratio is tested with a z-test (normal approximation, 1.96), ignoring the t-based
# uncertainty of each fit. Holm adjustment is applied within each cell line only.
# Only compare IC50s that were actually estimated with a usable standard error
estimated_ic50 <- ic50_results |>
  filter(status == "estimated", is.finite(se))

pairwise_by_cell_line <- lapply(CELL_LINES, function(cell_line_name) {

  cell_line_ic50 <- estimated_ic50 |> filter(cell_line == cell_line_name)
  if (nrow(cell_line_ic50) < 2) {
    return(NULL)
  }

  # (row_a, row_b are named to avoid clashing with the compound_a/compound_b columns built below)
  # All unordered pairs of compounds (each column of pair_index is one pair)
  pair_index <- combn(nrow(cell_line_ic50), 2)

  pair_rows <- lapply(seq_len(ncol(pair_index)), function(j) {
    row_a <- cell_line_ic50[pair_index[1, j], ]
    row_b <- cell_line_ic50[pair_index[2, j], ]

    # Log ratio of IC50s and its standard error (curves treated as independent)
    log_ratio    <- log(row_a$ic50 / row_b$ic50)
    log_ratio_se <- sqrt((row_a$se / row_a$ic50)^2 +
                         (row_b$se / row_b$ic50)^2)

    tibble(cell_line      = cell_line_name,
           compound_a     = as.character(row_a$compound),
           compound_b     = as.character(row_b$compound),
           ic50_a         = row_a$ic50,
           ic50_b         = row_b$ic50,
           ratio_a_over_b = exp(log_ratio),
           lower95        = exp(log_ratio - 1.96 * log_ratio_se),
           upper95        = exp(log_ratio + 1.96 * log_ratio_se),
           z              = log_ratio / log_ratio_se,
           p_value        = 2 * pnorm(-abs(log_ratio / log_ratio_se)))
  })

  bind_rows(pair_rows)
})

ic50_pairwise_compounds <- bind_rows(pairwise_by_cell_line) |>
  group_by(cell_line) |>
  mutate(p_holm = p.adjust(p_value, "holm")) |>
  ungroup()

write_out(ic50_pairwise_compounds, "06", "ic50_pairwise_compounds")


# =============================================================================
# (b) Cell-line sensitivity within each compound
#     - two-way ANOVA: viability ~ cell line * dilution step
#     - Tukey HSD for cell-line pairs
#     - extra-sum-of-squares F-test: one common curve vs one curve per cell line
# =============================================================================

# ASSUMPTION [A22]: ANOVA/Tukey assume normally distributed, equal-variance residuals and
# independent wells; dilution step is a factor, treating the same step number as
# comparable across cell lines (they share one dilution series within a compound).
# ASSUMPTION [A23]: the F-test assumes both models (one common curve vs one curve per cell
# line) are 4-parameter log-logistic with normal, constant-variance errors.
anova_tables   <- list()
tukey_tables   <- list()
curve_f_tables <- list()

for (compound_name in COMPOUND_ORDER) {

  compound_data <- viability_data |>
    filter(compound == compound_name) |>
    mutate(step = factor(dilution_step))

  # ---- ANOVA ----
  anova_fit   <- aov(viability ~ cell_line * step, data = compound_data)
  anova_table <- summary(anova_fit)[[1]]

  anova_tables[[compound_name]] <- tibble(
    compound = compound_name,
    term     = trimws(rownames(anova_table)),
    df       = anova_table$Df,
    sum_sq   = anova_table$`Sum Sq`,
    F        = anova_table$`F value`,
    p_value  = anova_table$`Pr(>F)`
  )

  # ---- Tukey HSD between cell lines ----
  tukey_table <- TukeyHSD(anova_fit, "cell_line")$cell_line

  tukey_tables[[compound_name]] <- tibble(
    compound               = compound_name,
    contrast               = rownames(tukey_table),
    diff_in_mean_viability = tukey_table[, "diff"],
    lower95                = tukey_table[, "lwr"],
    upper95                = tukey_table[, "upr"],
    p_adj                  = tukey_table[, "p adj"]
  )

  # ---- F-test: separate curve per cell line vs one common curve ----
  curve_f_tables[[compound_name]] <- tryCatch({
    separate_curves_fit <- drm(viability ~ conc, curveid = cell_line,
                               data = compound_data, fct = LL.4())
    common_curve_fit    <- drm(viability ~ conc,
                               data = compound_data, fct = LL.4())

    invisible(capture.output(f_test <- anova(common_curve_fit, separate_curves_fit)))

    tibble(compound = compound_name,
           F        = f_test[2, "F value"],
           df_num   = f_test[2, "Df"],
           df_den   = df.residual(separate_curves_fit),
           p_value  = f_test[2, "p value"])
  }, error = function(e) {
    tibble(compound = compound_name,
           F = NA_real_, df_num = NA_real_, df_den = NA_real_, p_value = NA_real_)
  })
}

write_out(bind_rows(anova_tables),   "06", "anova_cellline_x_dose")
write_out(bind_rows(tukey_tables),   "06", "tukey_cell_line_pairs")
write_out(bind_rows(curve_f_tables), "06", "curve_difference_F_test")


# =============================================================================
# (c) Ranking table: "which fraction is best vs the drugs?"
#     Model-free IC50 by linear interpolation (on log concentration) between
#     the two tested doses that bracket 50% viability.
# =============================================================================

# ASSUMPTION [A24]: viability changes linearly with log concentration between the two
# bracketing means; noise in the means is ignored and no uncertainty is reported.
interpolate_ic50 <- function(block_data) {

  mean_by_conc <- block_data |>
    filter(conc > 0) |>
    group_by(conc) |>
    summarise(mean_viability = mean(viability), .groups = "drop") |>
    arrange(conc)

  # First concentration at which mean viability drops to 50% or below
  below_50_idx <- which(mean_by_conc$mean_viability <= 50)
  if (length(below_50_idx) == 0) {
    return(NA_real_)                         # never reaches 50%
  }

  first_below <- min(below_50_idx)
  if (first_below == 1) {
    return(NA_real_)                         # already below 50% at the lowest dose
  }

  lower_dose  <- mean_by_conc[first_below - 1, ]   # viability > 50%
  higher_dose <- mean_by_conc[first_below, ]       # viability <= 50%

  fraction_of_way <- (lower_dose$mean_viability - 50) /
                     (lower_dose$mean_viability - higher_dose$mean_viability)

  exp(log(lower_dose$conc) + fraction_of_way * (log(higher_dose$conc) - log(lower_dose$conc)))
}

ic50_4pl_for_join <- ic50_results |>
  dplyr::select(compound, cell_line, ic50_4PL = ic50, status)

ic50_interpolated_vs_4pl <- viability_data |>
  group_by(compound, cell_line) |>
  group_modify(~ tibble(
    ic50_interpolated     = interpolate_ic50(.x),
    viability_at_max_conc = mean(.x$viability[.x$conc == max(.x$conc)]),
    max_conc              = max(.x$conc)
  )) |>
  ungroup() |>
  left_join(ic50_4pl_for_join, by = c("compound", "cell_line"))

write_out(ic50_interpolated_vs_4pl, "06", "ic50_interpolated_vs_4PL")

print(as.data.frame(ic50_interpolated_vs_4pl |>
                      mutate(across(where(is.numeric), ~ signif(.x, 3)))))
