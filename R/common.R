# =============================================================================
# Shared helpers. Every analysis script sources this file (via script_root.R).
# Expects ROOT (the repository root) to be defined by the calling script.
#
# Calculation assumptions are marked 'ASSUMPTION [A#]' in the code; the full list
# is in the README ('Assumptions' section).
#
# Contents
#   1. Packages and settings
#   2. Locating the input data file
#   3. Output helpers
#   4. Reading the Excel sheet into a tidy table
#   5. Percent viability
#   6. Dose-response curve fitting
#   7. IC50 estimation with confidence intervals
# =============================================================================


# -----------------------------------------------------------------------------
# 1. Packages and settings
# -----------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(drc)
})

# Cell lines and compounds, in the order they should appear in tables and plots
CELL_LINES     <- c("Vero", "KAIMRC1", "MCF-10A")
COMPOUND_ORDER <- c("Doxorubicin",
                    "Mitoxantrone",
                    "Plant Aqueous Fraction",
                    "Plant Ethyl Acetate Fraction",
                    "Plant Chloroform Fraction")

# For compound x cell-line blocks with no 0 ug/ml control, the 100% reference is
# the mean signal at this many of the lowest tested concentrations.
# ASSUMPTION [A5]: the lowest concentrations have negligible effect, so their mean
# can stand in for an untreated (100% viable) control.
N_LOW_REF <- 2


# -----------------------------------------------------------------------------
# 2. Locating the input data file
# -----------------------------------------------------------------------------
# Put your .xlsx file in <repo>/data/ (any file name).
# Fallback: plant_results.xlsx in the repository root.
find_data_file <- function() {

  # Look for .xlsx files in data/, ignoring Excel's temporary lock files (~$...)
  xlsx_files <- list.files(file.path(ROOT, "data"),
                           pattern = "\\.xlsx$", full.names = TRUE, ignore.case = TRUE)
  xlsx_files <- xlsx_files[!grepl("^~\\$", basename(xlsx_files))]

  # Fall back to the legacy location if data/ has nothing
  legacy_file <- file.path(ROOT, "plant_results.xlsx")
  if (length(xlsx_files) == 0 && file.exists(legacy_file)) {
    xlsx_files <- legacy_file
  }

  if (length(xlsx_files) == 0) {
    stop("No .xlsx found. Put your data file in the 'data' folder: ",
         file.path(ROOT, "data"), call. = FALSE)
  }

  # ASSUMPTION [A7]: with several .xlsx files in data/, the newest one is the intended input.
  # If there are several files, use the most recently modified one
  if (length(xlsx_files) > 1) {
    xlsx_files <- xlsx_files[order(file.mtime(xlsx_files), decreasing = TRUE)]
    warning("Several .xlsx files in data/; using the newest: ",
            basename(xlsx_files[1]), call. = FALSE)
  }

  xlsx_files[1]
}

DATA_FILE <- find_data_file()
message("Using data file: ", DATA_FILE)


# -----------------------------------------------------------------------------
# 3. Output helpers
# -----------------------------------------------------------------------------
OUT_DIR  <- file.path(ROOT, "outputs")
RUN_DATE <- format(Sys.Date(), "%Y-%m-%d")
dir.create(OUT_DIR, showWarnings = FALSE)

# Every output file is saved in a folder for the run date: outputs/<YYYY-MM-DD>/<analysis>_<name>_<YYYY-MM-DD>.<ext>
out_path <- function(analysis, name, ext = "csv") {
  day_dir <- file.path(OUT_DIR, RUN_DATE)
  dir.create(day_dir, showWarnings = FALSE, recursive = TRUE)
  file.path(day_dir, sprintf("%s_%s_%s.%s", analysis, name, RUN_DATE, ext))
}

# Newest saved output file (any date folder) for an analysis step; NA if there is none
find_latest_output <- function(analysis, name, ext = "csv") {
  pattern <- sprintf("^%s_%s_[0-9-]+\\.%s$", analysis, name, ext)
  files <- list.files(OUT_DIR, pattern = pattern, recursive = TRUE, full.names = TRUE)
  if (length(files) == 0) return(NA_character_)
  files[order(sub(".*_([0-9-]+)\\.[a-z]+$", "\\1", basename(files)), decreasing = TRUE)][1]
}

# Write a data frame to a dated CSV in the outputs folder
write_out <- function(df, analysis, name) {
  csv_path <- out_path(analysis, name)
  write.csv(df, csv_path, row.names = FALSE)
  message("wrote ", csv_path)
  invisible(csv_path)
}


# -----------------------------------------------------------------------------
# 4. Reading the Excel sheet into a tidy table (one row per well)
# -----------------------------------------------------------------------------
# Sheet layout expected:
#   - a title row per compound (text in column 1, nothing else on the row)
#   - a header row, then one row per concentration:
#       column 1 = concentration, columns 2-4 = Vero, 5-7 = KAIMRC1, 8-10 = MCF-10A
#       (three replicates per cell line)
# ASSUMPTION [A1]: the sheet follows this layout exactly; compound titles must match
# COMPOUND_ORDER (others become NA).
# ASSUMPTION [A2]: all concentrations are in ug/ml; 0 means an untreated control.
# ASSUMPTION [A3]: the 3 columns per cell line are true, independent replicates.
read_long <- function() {

  # Step 1: read everything as text, then make a numeric copy of the matrix
  raw_sheet   <- read_excel(DATA_FILE, col_names = FALSE, col_types = "text",
                            .name_repair = "minimal")
  text_matrix <- as.matrix(raw_sheet)
  num_matrix  <- suppressWarnings(matrix(as.numeric(text_matrix), nrow(text_matrix)))

  # Step 2: find the compound title rows
  # (text in column 1, empty column 2, and column 1 is not a number)
  title_rows <- which(!is.na(text_matrix[, 1]) &
                      is.na(text_matrix[, 2]) &
                      is.na(num_matrix[, 1]))

  # Which sheet columns hold the replicates of each cell line
  replicate_columns <- list(Vero      = 2:4,
                            KAIMRC1   = 5:7,
                            `MCF-10A` = 8:10)

  # Step 3: walk down each compound's block, collecting one record per well
  well_records <- list()

  for (title_row in title_rows) {
    compound_name <- trimws(text_matrix[title_row, 1])
    row_index     <- title_row + 2          # skip the header row under the title

    # Data rows continue until the concentration column stops being numeric
    while (row_index <= nrow(text_matrix) && !is.na(num_matrix[row_index, 1])) {

      for (cell_line in names(replicate_columns)) {
        for (replicate_number in seq_along(replicate_columns[[cell_line]])) {

          sheet_column <- replicate_columns[[cell_line]][replicate_number]

          well_records[[length(well_records) + 1]] <- data.frame(
            compound  = compound_name,
            cell_line = cell_line,
            conc      = num_matrix[row_index, 1],
            replicate = replicate_number,
            signal    = num_matrix[row_index, sheet_column]
          )
        }
      }

      row_index <- row_index + 1
    }
  }

  # ASSUMPTION [A6]: dilution step 1 = highest concentration of each compound, and all
  # cell lines of a compound share the same concentration series.
  # Step 4: combine, set factor orders, and number the dilution steps
  # (step 1 = highest concentration of that compound)
  wells <- bind_rows(well_records) |>
    mutate(compound  = factor(compound,  COMPOUND_ORDER),
           cell_line = factor(cell_line, CELL_LINES)) |>
    group_by(compound) |>
    mutate(dilution_step = match(conc, sort(unique(conc), decreasing = TRUE))) |>
    ungroup()

  wells
}


# -----------------------------------------------------------------------------
# 5. Percent viability
# -----------------------------------------------------------------------------
# viability = signal / reference * 100, where the reference is calculated for each
# compound x cell-line block:
#   - the mean of the 0 ug/ml (untreated control) wells, if the block has them
#   - otherwise the mean of the `n_low` lowest tested concentrations
# Returns list(data = wells with reference + viability, refs = the references used).
# ASSUMPTION [A4]: signal is proportional to the number of viable cells, and the
# reference signal is 100% viability. No blank/background subtraction is applied,
# so 0% viability means a signal of exactly 0.
# ASSUMPTION [A5]: see N_LOW_REF above for blocks without a 0 ug/ml control.
add_viability <- function(wells, n_low = N_LOW_REF) {

  # Step 1: work out the reference signal for every compound x cell-line block
  references <- wells |>
    group_by(compound, cell_line) |>
    summarise(
      has_zero_control = any(conc == 0),

      reference = if (any(conc == 0)) {
        mean(signal[conc == 0])
      } else {
        lowest_concs <- head(sort(unique(conc)), n_low)
        mean(signal[conc %in% lowest_concs])
      },

      reference_type = if (any(conc == 0)) {
        "untreated control (0 ug/ml)"
      } else {
        sprintf("mean of %d lowest concentrations (no 0 control)", n_low)
      },

      .groups = "drop"
    ) |>
    dplyr::select(-has_zero_control)

  # Step 2: attach each block's reference to its wells and express signal as % of it
  wells_with_viability <- wells |>
    left_join(references, by = c("compound", "cell_line")) |>
    mutate(viability = signal / reference * 100)

  list(data = wells_with_viability, refs = references)
}

# Convenience: read the sheet and return per-well viability in one step
load_viability <- function() {
  add_viability(read_long())$data
}


# -----------------------------------------------------------------------------
# 6. Dose-response curve fitting
# -----------------------------------------------------------------------------
# 4-parameter log-logistic model (LL.4), all replicates of a block fitted jointly.
# Returns the fitted model, or NULL if the fit fails to converge.
# ASSUMPTION [A8]: viability follows a sigmoidal 4-parameter log-logistic curve on
# the log-concentration scale; hill, bottom, top and EC50 are all estimated freely
# (bottom/top are NOT forced to 0 and 100).
# ASSUMPTION [A9]: the individual wells (not the means) are fitted, with independent,
# normally distributed errors of constant variance.
fit_one <- function(block_data) {
  tryCatch(
    suppressWarnings(
      drm(viability ~ conc, data = block_data,
          fct = LL.4(names = c("hill", "bottom", "top", "ec50")))
    ),
    error = function(e) NULL
  )
}

# Fit every compound x cell-line block.
# Returns one row per block with list-columns `data` (the wells) and `model` (the fit).
fit_all <- function(viability_data = load_viability()) {
  viability_data |>
    group_by(compound, cell_line) |>
    group_modify(function(block_data, group_key) {
      tibble(data  = list(block_data),
             model = list(fit_one(block_data)))
    }) |>
    ungroup()
}


# -----------------------------------------------------------------------------
# 7. IC50 estimation with confidence intervals
# -----------------------------------------------------------------------------
# Absolute or relative ED50 for one fitted model, with a delta-method standard error.
# The 95% CI is built on the log scale (estimate * exp(+/- t * se / estimate)) so the
# lower limit can never go negative.
# ASSUMPTION [A10]: 'absolute' = concentration giving 50% viability (50% of the control
# signal); 'relative' = halfway between the fitted top and bottom plateaus.
# ASSUMPTION [A11]: the estimate's sampling distribution is approximately normal on the
# log scale (delta method), with a t-distribution on the model's residual degrees of freedom.
# Returns c(estimate, se, lower95, upper95); all NA if the ED50 cannot be computed.
ed_row <- function(model, type) {

  ed_result <- tryCatch(
    suppressWarnings(ED(model, 50, type = type, interval = "none", display = FALSE)),
    error = function(e) NULL
  )

  # Reject failed, non-finite or non-positive estimates
  if (is.null(ed_result) || !is.finite(ed_result[1, 1]) || ed_result[1, 1] <= 0) {
    return(rep(NA_real_, 4))
  }

  estimate        <- ed_result[1, 1]
  standard_error  <- ed_result[1, 2]
  t_critical      <- qt(0.975, max(df.residual(model), 1))
  log_scale_width <- t_critical * standard_error / estimate

  c(estimate,
    standard_error,
    estimate * exp(-log_scale_width),
    estimate * exp(+log_scale_width))
}

# IC50 summary for one fitted block, with an explicit status:
#   "estimated"            absolute IC50 (conc at 50% viability) lies inside the tested range
#   "> max tested"         mean viability at the highest concentration is still above 50%
#   "outside tested range" / "fit failed"
# ASSUMPTION [A12]: an IC50 is only reported if it lies within the tested concentration
# range (no extrapolation); if mean viability at the highest dose is still above 50%,
# the IC50 is reported as '> max tested' instead of being extrapolated.
# ASSUMPTION [A13]: viability crosses 50% once going up in concentration (bracket_conc
# uses the first crossing).
ic50_summary <- function(block_data, model) {

  # Step 1: describe the tested range
  max_conc          <- max(block_data$conc)
  min_conc          <- min(block_data$conc[block_data$conc > 0])
  viability_at_max  <- mean(block_data$viability[block_data$conc == max_conc])

  # Step 2: find the two tested concentrations either side of the first crossing
  # below 50% viability (going up in concentration)
  mean_by_conc <- block_data |>
    filter(conc > 0) |>
    group_by(conc) |>
    summarise(mean_viability = mean(viability), .groups = "drop") |>
    arrange(conc)

  below_50_idx <- which(mean_by_conc$mean_viability <= 50)

  bracket_conc <- if (length(below_50_idx) > 0 && min(below_50_idx) > 1) {
    first_below <- min(below_50_idx)
    sprintf("%s-%s",
            signif(mean_by_conc$conc[first_below - 1], 4),
            signif(mean_by_conc$conc[first_below], 4))
  } else {
    NA_character_
  }

  range_info <- tibble(max_conc              = max_conc,
                       min_conc              = min_conc,
                       viability_at_max_conc = viability_at_max,
                       bracket_conc          = bracket_conc)

  # Step 3: relative EC50 (always tried) and absolute IC50 (only if 50% is reached)
  no_estimate <- rep(NA_real_, 4)

  relative_fit <- if (is.null(model)) no_estimate else ed_row(model, "relative")
  absolute_fit <- if (is.null(model) || viability_at_max > 50) no_estimate else ed_row(model, "absolute")

  # Step 4: classify the result
  status <- if (viability_at_max > 50) {
    "> max tested"
  } else if (is.null(model) || is.na(absolute_fit[1])) {
    "fit failed"
  } else if (absolute_fit[1] > max_conc || absolute_fit[1] < min_conc) {
    "outside tested range"
  } else {
    "estimated"
  }

  is_estimated <- status == "estimated"

  # Step 5: assemble the row (absolute IC50 columns are filled only when estimated)
  ci_note <- if (is_estimated && anyNA(absolute_fit[3:4])) {
    "CI not computable (steep/degenerate fit); see bracket_conc"
  } else {
    NA_character_
  }

  result <- tibble(
    status      = status,
    ic50        = if (is_estimated) absolute_fit[1] else NA_real_,
    se          = if (is_estimated) absolute_fit[2] else NA_real_,
    lower95     = if (is_estimated) absolute_fit[3] else NA_real_,
    upper95     = if (is_estimated) absolute_fit[4] else NA_real_,
    ci_note     = ci_note,
    rel_ic50    = relative_fit[1],
    rel_se      = relative_fit[2],
    rel_lower95 = relative_fit[3],
    rel_upper95 = relative_fit[4]
  )

  bind_cols(range_info, result)
}

# IC50 summary table: one row per compound x cell-line block
ic50_table <- function(fits = fit_all()) {
  block_summaries <- lapply(seq_len(nrow(fits)), function(i) {
    bind_cols(fits[i, c("compound", "cell_line")],
              ic50_summary(fits$data[[i]], fits$model[[i]]))
  })
  bind_rows(block_summaries)
}
