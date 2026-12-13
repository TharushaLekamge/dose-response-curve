# =============================================================================
# Analysis 3: 4-parameter log-logistic fits per compound x cell line
# =============================================================================

# ---- Setup: locate and load the shared helpers ------------------------------
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_path)), "..", "R", "script_root.R"))


# ---- Step 1: fit a curve to every compound x cell-line block ----------------
fits <- fit_all()


# ---- Step 2: extract the fitted parameters of each curve --------------------
parameter_rows <- lapply(seq_len(nrow(fits)), function(i) {

  model     <- fits$model[[i]]
  block_key <- fits[i, c("compound", "cell_line")]

  # A failed fit is recorded as not converged, with no parameters
  if (is.null(model)) {
    return(bind_cols(block_key, tibble(converged = FALSE)))
  }

  coefficients <- summary(model)$coefficients   # column 1 = estimate, column 2 = std. error

  bind_cols(block_key, tibble(
    converged     = TRUE,
    hill          = coefficients["hill:(Intercept)",   1],
    hill_se       = coefficients["hill:(Intercept)",   2],
    bottom        = coefficients["bottom:(Intercept)", 1],
    bottom_se     = coefficients["bottom:(Intercept)", 2],
    top           = coefficients["top:(Intercept)",    1],
    top_se        = coefficients["top:(Intercept)",    2],
    ec50_relative = coefficients["ec50:(Intercept)",   1],
    ec50_se       = coefficients["ec50:(Intercept)",   2],
    residual_se   = summary(model)$rseMat[1],
    df_resid      = df.residual(model),
    aic           = AIC(model)
  ))
})

fit_parameters <- bind_rows(parameter_rows)
write_out(fit_parameters, "03", "fit_parameters")


# ---- Step 3: predict each curve on a smooth concentration grid (for plotting) -
fitted_curve_rows <- lapply(seq_len(nrow(fits)), function(i) {

  model      <- fits$model[[i]]
  block_data <- fits$data[[i]]

  if (is.null(model)) {
    return(NULL)
  }

  # ASSUMPTION [A17]: curves are drawn only from half the lowest non-zero dose upward;
  # the 0 ug/ml control cannot be shown on a log axis.
  # 200 log-spaced concentrations, from half the lowest non-zero dose to the highest
  lowest_nonzero_conc <- min(block_data$conc[block_data$conc > 0])
  highest_conc        <- max(block_data$conc)
  conc_grid <- exp(seq(log(lowest_nonzero_conc / 2), log(highest_conc), length.out = 200))

  tibble(compound         = fits$compound[i],
         cell_line        = fits$cell_line[i],
         conc             = conc_grid,
         fitted_viability = predict(model, data.frame(conc = conc_grid)))
})

fitted_curves <- bind_rows(fitted_curve_rows)
write_out(fitted_curves, "03", "fitted_curves")


# ---- Step 4: report how many fits converged ---------------------------------
message(sum(fit_parameters$converged), " of ", nrow(fit_parameters), " fits converged.")
