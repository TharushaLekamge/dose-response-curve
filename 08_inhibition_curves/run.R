# =============================================================================
# Analysis 8: percentage inhibition (y) vs log10 concentration (x)
#   inhibition = 100 - % viability
# Reads the outputs of analyses 2-4 (run those first; see run_all.R / run_all.sh).
# This file is self-contained: it does not source R/common.R.
# =============================================================================

# ---- Setup: self-contained (does not use R/common.R) -------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

# Repository root = the folder above this script's folder (works from any working directory)
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
ROOT        <- normalizePath(file.path(dirname(script_path), ".."))

# Where results are read from / written to, and the date stamp used in file names
OUT_DIR  <- file.path(ROOT, "outputs")
RUN_DATE <- format(Sys.Date(), "%Y-%m-%d")
dir.create(OUT_DIR, showWarnings = FALSE)

# Display order of compounds and cell lines
COMPOUND_ORDER <- c("Doxorubicin",
                    "Mitoxantrone",
                    "Plant Aqueous Fraction",
                    "Plant Ethyl Acetate Fraction",
                    "Plant Chloroform Fraction")
CELL_LINES     <- c("Vero", "KAIMRC1", "MCF-10A")

# Output files are named <analysis>_<name>_<YYYY-MM-DD>.<ext>
# and are saved in a folder for the run date: outputs/<YYYY-MM-DD>/
out_path <- function(analysis, name, ext = "csv") {
  day_dir <- file.path(OUT_DIR, RUN_DATE)
  dir.create(day_dir, showWarnings = FALSE, recursive = TRUE)
  file.path(day_dir, sprintf("%s_%s_%s.%s", analysis, name, RUN_DATE, ext))
}

# Write a data frame to a dated CSV in the outputs folder
write_out <- function(df, analysis, name) {
  csv_path <- out_path(analysis, name)
  write.csv(df, csv_path, row.names = FALSE)
  message("wrote ", csv_path)
  invisible(csv_path)
}


# ---- Step 1: helpers to load earlier results --------------------------------
# Read the most recent output file for a given analysis step
read_latest_output <- function(analysis, name) {
  pattern        <- sprintf("^%s_%s_[0-9-]+\\.csv$", analysis, name)
  matching_files <- list.files(OUT_DIR, pattern = pattern, recursive = TRUE, full.names = TRUE)
  if (length(matching_files) == 0) {
    stop("Missing output ", analysis, "_", name, " - run that analysis first.")
  }
  run_dates   <- sub(".*_([0-9-]+)\\.csv$", "\\1", basename(matching_files))
  newest_file <- matching_files[order(run_dates, decreasing = TRUE)][1]
  read.csv(newest_file, check.names = FALSE)
}

# Restore factor ordering (CSV files lose it)
set_factor_levels <- function(df) {
  df$compound  <- factor(df$compound,  COMPOUND_ORDER)
  df$cell_line <- factor(df$cell_line, CELL_LINES)
  df
}


# ---- Step 2: convert viability to inhibition --------------------------------
# ASSUMPTION [A27]: inhibition = 100 - viability, so it is relative to the same reference
# as viability (see A4/A5), and can be negative (signal above reference) or above 100
# (signal below zero). SEM is unchanged by the subtraction.
# ASSUMPTION [A17]: 0 ug/ml is dropped because log10(0) is undefined.
# Measured points: mean viability per concentration (0 ug/ml dropped: no log10)
inhibition_points <- set_factor_levels(read_latest_output("02", "replicate_stats")) |>
  filter(conc > 0) |>
  mutate(inhibition = 100 - mean_viability,
         log_conc   = log10(conc))

# Fitted curves: predicted viability on a fine concentration grid
inhibition_curves <- set_factor_levels(read_latest_output("03", "fitted_curves")) |>
  mutate(inhibition = 100 - fitted_viability,
         log_conc   = log10(conc))

# Series where no curve could be fitted: join their means with a dotted line
fitted_series <- unique(paste(inhibition_curves$compound, inhibition_curves$cell_line))

unfitted_means <- inhibition_points |>
  filter(!paste(compound, cell_line) %in% fitted_series) |>
  arrange(compound, cell_line, log_conc)

# Estimated IC50s: marked on the 50% inhibition line
ic50_markers <- set_factor_levels(read_latest_output("04", "ic50_with_ci")) |>
  filter(status == "estimated") |>
  mutate(log_conc = log10(ic50))


# ---- Step 3: save the plotted points ----------------------------------------
write_out(inhibition_points |>
            dplyr::select(compound, cell_line, conc,
                          log10_conc      = log_conc,
                          mean_inhibition = inhibition,
                          sem             = sem_viability),
          "08", "inhibition_points")


# ---- Step 4: plot styling ---------------------------------------------------
short_names <- c(Doxorubicin                    = "Doxorubicin",
                 Mitoxantrone                   = "Mitoxantrone",
                 `Plant Aqueous Fraction`       = "Aqueous fraction",
                 `Plant Ethyl Acetate Fraction` = "Ethyl acetate fraction",
                 `Plant Chloroform Fraction`    = "Chloroform fraction")

# Validated categorical palette slots 1-3; shape is the secondary encoding
CELL_LINE_COLOURS <- c(Vero = "#257de0", KAIMRC1 = "#f47230", `MCF-10A` = "#00b894")
CELL_LINE_SHAPES  <- c(Vero = 15,        KAIMRC1 = 16,        `MCF-10A` = 17)


# ---- Step 5: build the plot -------------------------------------------------
inhibition_plot <- ggplot() +
  geom_hline(yintercept = 50, linetype = "22", colour = "#9c9c9c", linewidth = 0.4) +
  geom_line(data = inhibition_curves,
            aes(log_conc, inhibition, colour = cell_line), linewidth = 0.8) +
  geom_line(data = unfitted_means,
            aes(log_conc, inhibition, colour = cell_line), linewidth = 0.6, linetype = "13") +
  geom_errorbar(data = inhibition_points,
                aes(log_conc,
                    ymin = inhibition - sem_viability,
                    ymax = inhibition + sem_viability,
                    colour = cell_line),
                width = 0.05, linewidth = 0.4) +
  geom_point(data = inhibition_points,
             aes(log_conc, inhibition, colour = cell_line, shape = cell_line), size = 2) +
  geom_point(data = ic50_markers,
             aes(log_conc, 50, colour = cell_line),
             shape = 4, size = 3, stroke = 1, show.legend = FALSE) +
  scale_colour_manual(values = CELL_LINE_COLOURS, name = NULL) +
  scale_shape_manual(values = CELL_LINE_SHAPES,   name = NULL) +
  scale_y_continuous(breaks = seq(-20, 100, 20)) +
  facet_wrap(~ compound, scales = "free_x", ncol = 2, labeller = as_labeller(short_names)) +
  labs(title    = "Percentage inhibition vs log concentration",
       subtitle = paste0("Inhibition = 100 − % viability. Mean ± SEM with fitted 4-parameter curve; ",
                         "× on the dashed 50% line = estimated IC50;\ndotted = no curve fitted"),
       x = "log10 concentration (µg/ml)",
       y = "Inhibition (%)") +
  theme_minimal(base_size = 11) +
  theme(plot.background  = element_rect(fill = "white", colour = NA),
        text             = element_text(colour = "#191919"),
        axis.text        = element_text(colour = "#666666"),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "#ececec", linewidth = 0.3),
        legend.position  = "bottom",
        strip.text       = element_text(face = "bold", hjust = 0),
        plot.title       = element_text(face = "bold"))


# ---- Step 6: save the plot --------------------------------------------------
png_path <- out_path("08", "inhibition_vs_log_conc", "png")
ggsave(png_path, inhibition_plot, width = 10, height = 10, dpi = 200)
message("wrote ", png_path)
