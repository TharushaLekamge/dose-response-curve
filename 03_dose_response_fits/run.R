# Analysis 3: 4-parameter log-logistic fits per compound x cell line
.f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(.f)), "..", "R", "script_root.R"))

fits <- fit_all()
params <- bind_rows(lapply(seq_len(nrow(fits)), function(i) {
  m <- fits$model[[i]]; key <- fits[i, c("compound", "cell_line")]
  if (is.null(m)) return(bind_cols(key, tibble(converged = FALSE)))
  cf <- summary(m)$coefficients
  bind_cols(key, tibble(converged = TRUE,
    hill = cf["hill:(Intercept)", 1], hill_se = cf["hill:(Intercept)", 2],
    bottom = cf["bottom:(Intercept)", 1], bottom_se = cf["bottom:(Intercept)", 2],
    top = cf["top:(Intercept)", 1], top_se = cf["top:(Intercept)", 2],
    ec50_relative = cf["ec50:(Intercept)", 1], ec50_se = cf["ec50:(Intercept)", 2],
    residual_se = summary(m)$rseMat[1], df_resid = df.residual(m), aic = AIC(m)))
}))
write_out(params, "03", "fit_parameters")

grid <- bind_rows(lapply(seq_len(nrow(fits)), function(i) {
  m <- fits$model[[i]]; d <- fits$data[[i]]
  if (is.null(m)) return(NULL)
  x <- exp(seq(log(min(d$conc[d$conc > 0]) / 2), log(max(d$conc)), length.out = 200))
  tibble(compound = fits$compound[i], cell_line = fits$cell_line[i], conc = x,
         fitted_viability = predict(m, data.frame(conc = x)))
}))
write_out(grid, "03", "fitted_curves")
message(sum(params$converged), " of ", nrow(params), " fits converged.")
