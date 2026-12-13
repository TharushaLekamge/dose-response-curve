# Shared helpers. Every analysis script sources this file.
# Expects ROOT (repository root) to be defined by the calling script.
suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(tidyr); library(drc)
})

# Data file: drop your .xlsx into <repo>/data/ (any file name). Fallback: plant_results.xlsx in the repo root.
find_data_file <- function() {
  f <- list.files(file.path(ROOT, "data"), pattern = "\\.xlsx$", full.names = TRUE, ignore.case = TRUE)
  f <- f[!grepl("^~\\$", basename(f))]            # ignore Excel lock files
  if (!length(f) && file.exists(file.path(ROOT, "plant_results.xlsx"))) f <- file.path(ROOT, "plant_results.xlsx")
  if (!length(f)) stop("No .xlsx found. Put your data file in the 'data' folder: ", file.path(ROOT, "data"), call. = FALSE)
  if (length(f) > 1) { f <- f[order(file.mtime(f), decreasing = TRUE)]
    warning("Several .xlsx files in data/; using the newest: ", basename(f[1]), call. = FALSE) }
  f[1]
}
DATA_FILE <- find_data_file()
message("Using data file: ", DATA_FILE)
OUT_DIR   <- file.path(ROOT, "outputs")
RUN_DATE  <- format(Sys.Date(), "%Y-%m-%d")
dir.create(OUT_DIR, showWarnings = FALSE)

CELLS <- c("Vero", "KAIMRC1", "MCF-10A")
COMPOUND_ORDER <- c("Doxorubicin", "Mitoxantrone", "Plant Aqueous Fraction",
                    "Plant Ethyl Acetate Fraction", "Plant Chloroform Fraction")
N_LOW_REF <- 2   # blocks with no 0 ug/ml control: reference = mean of this many lowest concentrations

# ---- output helpers: every file is tagged <analysis>_<name>_<YYYY-MM-DD>.<ext>
out_path <- function(analysis, name, ext = "csv")
  file.path(OUT_DIR, sprintf("%s_%s_%s.%s", analysis, name, RUN_DATE, ext))
write_out <- function(df, analysis, name) {
  p <- out_path(analysis, name)
  write.csv(df, p, row.names = FALSE)
  message("wrote ", p)
  invisible(p)
}

# ---- read the sheet into a tidy long table (one row per well)
read_long <- function() {
  x <- read_excel(DATA_FILE, col_names = FALSE, col_types = "text", .name_repair = "minimal")
  m <- as.matrix(x)
  num <- suppressWarnings(matrix(as.numeric(m), nrow(m)))
  titles <- which(!is.na(m[, 1]) & is.na(m[, 2]) & is.na(num[, 1]))
  col_sets <- list(Vero = 2:4, KAIMRC1 = 5:7, `MCF-10A` = 8:10)
  out <- list()
  for (t in titles) {
    compound <- trimws(m[t, 1])
    r <- t + 2
    while (r <= nrow(m) && !is.na(num[r, 1])) {
      for (cl in names(col_sets)) for (k in seq_along(col_sets[[cl]]))
        out[[length(out) + 1]] <- data.frame(compound = compound, cell_line = cl,
          conc = num[r, 1], replicate = k, signal = num[r, col_sets[[cl]][k]])
      r <- r + 1
    }
  }
  d <- bind_rows(out) |>
    mutate(compound = factor(compound, COMPOUND_ORDER), cell_line = factor(cell_line, CELLS)) |>
    group_by(compound) |>
    mutate(dilution_step = match(conc, sort(unique(conc), decreasing = TRUE))) |>
    ungroup()
  d
}

# ---- % viability relative to a per-compound/cell-line reference
# Reference = mean of 0 ug/ml wells if present, otherwise the mean of the N_LOW_REF lowest concentrations.
add_viability <- function(d, n_low = N_LOW_REF) {
  refs <- d |> group_by(compound, cell_line) |>
    summarise(
      has_zero = any(conc == 0),
      reference = if (any(conc == 0)) mean(signal[conc == 0]) else
        mean(signal[conc %in% head(sort(unique(conc)), n_low)]),
      reference_type = if (any(conc == 0)) "untreated control (0 ug/ml)" else
        sprintf("mean of %d lowest concentrations (no 0 control)", n_low),
      .groups = "drop") |> dplyr::select(-has_zero)
  list(data = left_join(d, refs, by = c("compound", "cell_line")) |>
         mutate(viability = signal / reference * 100),
       refs = refs)
}

load_viability <- function() add_viability(read_long())$data

# ---- dose-response fitting (4-parameter log-logistic, all replicates fitted jointly)
fit_one <- function(d) {
  tryCatch(suppressWarnings(drm(viability ~ conc, data = d,
             fct = LL.4(names = c("hill", "bottom", "top", "ec50")))),
           error = function(e) NULL)
}
fit_all <- function(v = load_viability()) {
  v |> group_by(compound, cell_line) |> group_modify(function(d, key) {
    tibble(data = list(d), model = list(fit_one(d)))
  }) |> ungroup()
}

# Absolute / relative ED50 with delta-method SE; the 95% CI is built on the log scale
# (est * exp(+-t * se/est)) so the lower limit can never go negative.
ed_row <- function(m, type) {
  r <- tryCatch(suppressWarnings(ED(m, 50, type = type, interval = "none", display = FALSE)),
                error = function(e) NULL)
  if (is.null(r) || !is.finite(r[1, 1]) || r[1, 1] <= 0) return(rep(NA_real_, 4))
  est <- r[1, 1]; se <- r[1, 2]
  tq <- qt(0.975, max(df.residual(m), 1))
  c(est, se, est * exp(-tq * se / est), est * exp(tq * se / est))
}

# IC50 summary for one fitted curve, with an explicit status.
# status: "estimated"   absolute IC50 (conc at 50% viability) lies inside the tested range
#         "> max tested" mean viability at the highest concentration is still above 50%
#         "outside tested range" / "fit failed"
ic50_summary <- function(d, m) {
  mx <- max(d$conc); mn <- min(d$conc[d$conc > 0])
  top_mean <- mean(d$viability[d$conc == mx])
  # bracket: tested concentrations either side of the first crossing below 50% (ascending conc)
  cm <- d |> filter(conc > 0) |> group_by(conc) |> summarise(v = mean(viability), .groups = "drop") |> arrange(conc)
  k <- which(cm$v <= 50)
  bracket <- if (length(k) && min(k) > 1) sprintf("%s-%s", signif(cm$conc[min(k) - 1], 4), signif(cm$conc[min(k)], 4)) else NA_character_
  base <- tibble(max_conc = mx, min_conc = mn, viability_at_max_conc = top_mean, bracket_conc = bracket)
  empty <- rep(NA_real_, 4)
  rel <- if (is.null(m)) empty else ed_row(m, "relative")
  abs_ <- if (is.null(m) || top_mean > 50) empty else ed_row(m, "absolute")
  status <- if (top_mean > 50) "> max tested"
            else if (is.null(m) || is.na(abs_[1])) "fit failed"
            else if (abs_[1] > mx || abs_[1] < mn) "outside tested range"
            else "estimated"
  est <- status == "estimated"
  bind_cols(base, tibble(status = status,
    ic50 = if (est) abs_[1] else NA_real_, se = if (est) abs_[2] else NA_real_,
    lower95 = if (est) abs_[3] else NA_real_, upper95 = if (est) abs_[4] else NA_real_,
    ci_note = if (est && anyNA(abs_[3:4])) "CI not computable (steep/degenerate fit); see bracket_conc" else NA_character_,
    rel_ic50 = rel[1], rel_se = rel[2], rel_lower95 = rel[3], rel_upper95 = rel[4]))
}
ic50_table <- function(fits = fit_all()) {
  bind_rows(lapply(seq_len(nrow(fits)), function(i)
    bind_cols(fits[i, c("compound", "cell_line")], ic50_summary(fits$data[[i]], fits$model[[i]]))))
}
