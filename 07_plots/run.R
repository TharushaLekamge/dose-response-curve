# =============================================================================
# Analysis 7: figures
# Reads the outputs of analyses 2-5 (run those first; see run_all.R / run_all.sh).
# This file is self-contained: it does not source R/common.R.
#   1. dose-response curves        3. selectivity index
#   2. IC50 with 95% CI            4. viability heatmap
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


# ---- Step 1: load the results of the earlier analyses -----------------------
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
  df$compound <- factor(df$compound, COMPOUND_ORDER)
  if ("cell_line" %in% names(df)) {
    df$cell_line <- factor(df$cell_line, CELL_LINES)
  }
  df
}

replicate_stats   <- set_factor_levels(read_latest_output("02", "replicate_stats"))
fitted_curves     <- set_factor_levels(read_latest_output("03", "fitted_curves"))
ic50_results      <- set_factor_levels(read_latest_output("04", "ic50_with_ci"))
selectivity_index <- read_latest_output("05", "selectivity_index")


# ---- Step 2: plot styling ---------------------------------------------------
# Short compound names for facet and axis labels
short_names <- c(Doxorubicin                    = "Doxorubicin",
                 Mitoxantrone                   = "Mitoxantrone",
                 `Plant Aqueous Fraction`       = "Aqueous fraction",
                 `Plant Ethyl Acetate Fraction` = "Ethyl acetate fraction",
                 `Plant Chloroform Fraction`    = "Chloroform fraction")

# Categorical slots 1-3 of the validated palette; point shape is the secondary
# encoding (colour contrast is below 3:1 for two of the slots).
CELL_LINE_COLOURS <- c(Vero = "#257de0", KAIMRC1 = "#f47230", `MCF-10A` = "#00b894")
CELL_LINE_SHAPES  <- c(Vero = 15,        KAIMRC1 = 16,        `MCF-10A` = 17)

TEXT_COLOUR       <- "#191919"
SECONDARY_COLOUR  <- "#666666"

plot_theme <- theme_minimal(base_size = 11) +
  theme(plot.background  = element_rect(fill = "white", colour = NA),
        text             = element_text(colour = TEXT_COLOUR),
        axis.text        = element_text(colour = SECONDARY_COLOUR),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "#ececec", linewidth = 0.3),
        legend.position  = "bottom",
        strip.text       = element_text(face = "bold", hjust = 0),
        plot.title       = element_text(face = "bold"))

cell_line_scales <- list(
  scale_colour_manual(values = CELL_LINE_COLOURS, name = NULL),
  scale_shape_manual(values = CELL_LINE_SHAPES,   name = NULL)
)

# Axis labels without scientific notation
plain_number_labels <- function(x) format(x, scientific = FALSE, drop0trailing = TRUE)

save_plot <- function(plot, name, width, height) {
  png_path <- out_path("07", name, "png")
  ggsave(png_path, plot, width = width, height = height, dpi = 200)
  message("wrote ", png_path)
}


# =============================================================================
# Figure 1: dose-response curves
#   Mean +/- SEM, fitted 4-parameter curve, dashed 50% line.
#   (0 ug/ml controls cannot be shown on a log axis, so they are dropped.)
# =============================================================================

# ASSUMPTION [A17]: 0 ug/ml controls are dropped from log-axis plots.
points_for_plot <- replicate_stats |> filter(conc > 0)

# Series where no curve could be fitted: join their means with a dotted line
# so they stay visible
fitted_series <- unique(paste(fitted_curves$compound, fitted_curves$cell_line))

unfitted_means <- points_for_plot |>
  filter(!paste(compound, cell_line) %in% fitted_series) |>
  arrange(compound, cell_line, conc)

# ASSUMPTION [A26]: the 'Mean ± SEM of 3 replicates' subtitle assumes n = 3 everywhere.
dose_response_plot <- ggplot() +
  geom_hline(yintercept = 50, linetype = "22", colour = "#9c9c9c", linewidth = 0.4) +
  geom_line(data = fitted_curves,
            aes(conc, fitted_viability, colour = cell_line), linewidth = 0.8) +
  geom_line(data = unfitted_means,
            aes(conc, mean_viability, colour = cell_line), linewidth = 0.6, linetype = "13") +
  geom_errorbar(data = points_for_plot,
                aes(conc,
                    ymin = mean_viability - sem_viability,
                    ymax = mean_viability + sem_viability,
                    colour = cell_line),
                width = 0.06, linewidth = 0.4) +
  geom_point(data = points_for_plot,
             aes(conc, mean_viability, colour = cell_line, shape = cell_line), size = 2) +
  scale_x_log10(labels = plain_number_labels) +
  cell_line_scales +
  facet_wrap(~ compound, scales = "free_x", ncol = 2, labeller = as_labeller(short_names)) +
  labs(title    = "Dose-response curves by cell line",
       subtitle = paste0("Mean ± SEM of 3 replicates with fitted 4-parameter log-logistic curve; ",
                         "dashed line = 50% viability;\ndotted = no curve could be fitted (means joined)"),
       x = "Concentration (µg/ml, log scale)",
       y = "Viability (% of reference)") +
  plot_theme

save_plot(dose_response_plot, "dose_response_curves", width = 10, height = 10)


# =============================================================================
# Figure 2: IC50 with 95% CI
#   IC50s that could not be estimated (> max tested) are drawn as a hollow
#   triangle at the top of the tested range.
# =============================================================================

ic50_results$label <- short_names[as.character(ic50_results$compound)]
ic50_results$label <- factor(ic50_results$label, unname(short_names))

ic50_estimated  <- ic50_results |> filter(status == "estimated")
ic50_above_max  <- ic50_results |> filter(status == "> max tested")

dodge <- position_dodge(width = 0.6)

ic50_plot <- ggplot(ic50_results,
                    aes(label, colour = cell_line, shape = cell_line, group = cell_line)) +
  geom_linerange(data = ic50_estimated, aes(ymin = lower95, ymax = upper95),
                 position = dodge, linewidth = 0.6, na.rm = TRUE) +
  geom_point(data = ic50_estimated, aes(y = ic50),
             position = dodge, size = 3, na.rm = TRUE) +
  geom_point(data = ic50_above_max, aes(y = max_conc),
             position = dodge, size = 3, shape = 2, stroke = 0.9) +
  scale_y_log10(labels = plain_number_labels) +
  coord_cartesian(ylim = c(0.3, 400)) +
  cell_line_scales +
  labs(title    = "IC50 by compound and cell line",
       subtitle = paste0("Filled = estimated IC50 with 95% CI (lines run off the plot where the CI exceeds the axis).\n",
                         "Hollow triangle = IC50 above the highest tested concentration (drawn at that concentration)"),
       x = NULL,
       y = "IC50 (µg/ml, log scale)") +
  plot_theme +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))

save_plot(ic50_plot, "ic50_comparison", width = 9, height = 6)


# =============================================================================
# Figure 3: selectivity index (normal / KAIMRC1)
#   SI > 1 means more potent against the cancer line.
# =============================================================================

selectivity_index$compound         <- factor(short_names[selectivity_index$compound], unname(short_names))
selectivity_index$normal_cell_line <- factor(selectivity_index$normal_cell_line, CELL_LINES)

selectivity_plottable <- selectivity_index |> filter(!is.na(SI))

selectivity_plot <- ggplot(selectivity_plottable,
                           aes(compound, SI,
                               colour = normal_cell_line, shape = normal_cell_line,
                               group = normal_cell_line)) +
  geom_hline(yintercept = 1, colour = "#9c9c9c", linewidth = 0.4) +
  geom_linerange(aes(ymin = SI_lower95, ymax = SI_upper95),
                 position = dodge, linewidth = 0.6, na.rm = TRUE) +
  geom_point(aes(shape = ifelse(SI_type == "ratio", "ratio", "lower_bound")),
             position = dodge, size = 3) +
  scale_shape_manual(values = c(ratio = 16, lower_bound = 2),
                     labels = c(ratio = "SI (ratio)", lower_bound = "SI lower bound"),
                     name = NULL) +
  scale_colour_manual(values = CELL_LINE_COLOURS, name = "Normal comparator") +
  scale_y_log10() +
  labs(title    = "Selectivity index = IC50(normal cells) / IC50(KAIMRC1)",
       subtitle = paste0("Above the line (SI > 1) = more potent against the cancer line. ",
                         "Triangles are lower bounds (normal-cell IC50 not reached)."),
       x = NULL,
       y = "SI (log scale)") +
  plot_theme +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))

save_plot(selectivity_plot, "selectivity_index", width = 9, height = 5.5)


# =============================================================================
# Figure 4: heatmap of mean viability
#   Columns = dilution step (1 = highest concentration). Values are capped at
#   150% so the colour scale stays readable.
# =============================================================================

# ASSUMPTION [A25]: viability above 150% is shown as 150% (display only; no data change).
heatmap_plot <- ggplot(replicate_stats,
                       aes(factor(dilution_step), cell_line, fill = pmin(mean_viability, 150))) +
  geom_tile(colour = "white", linewidth = 0.8) +
  scale_fill_gradient(low = "#0e3d7e", high = "#cce3fd", limits = c(0, 150),
                      name = "Viability (%)\n(capped at 150)") +
  facet_wrap(~ compound, ncol = 1, labeller = as_labeller(short_names)) +
  scale_y_discrete(limits = rev) +
  labs(title    = "Mean viability across the dilution series",
       subtitle = "Step 1 = highest concentration; the drug series' last step is the 0 µg/ml control",
       x = "Dilution step",
       y = NULL) +
  plot_theme +
  theme(panel.grid = element_blank())

save_plot(heatmap_plot, "viability_heatmap", width = 9, height = 9)
