# =============================================================================
# Percentage inhibition vs log10 concentration  (single, self-contained script)
#
#   % viability  = signal / reference * 100
#   % inhibition = 100 - % viability
#
# Needs only R + the packages readxl, dplyr, ggplot2, drc  (install with
# install.packages(c("readxl", "dplyr", "ggplot2", "drc"))).
# It does NOT use the results of any other script.
#
# Usage:
#   Rscript percentage_inhibition.R                 # uses the .xlsx in the data/ folder
#   Rscript percentage_inhibition.R my_file.xlsx    # or give the file explicitly
#   (RStudio: open the file and click Source)
#
# Outputs (outputs/<YYYY-MM-DD>/):
#   inhibition_per_well_<date>.csv   every well: signal, reference, % viability, % inhibition
#   inhibition_summary_<date>.csv    mean, SD, SEM of % inhibition per concentration
#   inhibition_ic50_<date>.csv       IC50 (dose giving 50 % inhibition) per compound x cell line
#   inhibition_vs_log_conc_<date>.png  the plot
#
# Sheet layout expected: one block per compound = a title row, a header row, then one
# row per concentration (column 1 = concentration in ug/ml, columns 2-4 = Vero,
# 5-7 = KAIMRC1, 8-10 = MCF-10A, three replicates each).
# =============================================================================

suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(ggplot2); library(drc)
})

# ---- Settings ----------------------------------------------------------------
COMPOUNDS  <- c("Doxorubicin", "Mitoxantrone", "Plant Aqueous Fraction",
                "Plant Ethyl Acetate Fraction", "Plant Chloroform Fraction")
CELL_LINES <- c("Vero", "KAIMRC1", "MCF-10A")
REPLICATE_COLUMNS <- list(Vero = 2:4, KAIMRC1 = 5:7, `MCF-10A` = 8:10)
N_LOW_REF <- 2     # no 0 ug/ml control in a block -> 100 % = mean of this many lowest concentrations
RUN_DATE  <- format(Sys.Date(), "%Y-%m-%d")


# ---- Locate the data file and output folder ----------------------------------
args        <- commandArgs(trailingOnly = TRUE)
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
ROOT        <- if (!is.na(script_path)) dirname(normalizePath(script_path)) else getwd()

if (length(args) >= 1) {
  data_file <- args[1]
} else {
  found <- list.files(file.path(ROOT, "data"), pattern = "\\.xlsx$", full.names = TRUE, ignore.case = TRUE)
  found <- found[!grepl("^~\\$", basename(found))]               # ignore Excel lock files
  if (length(found) == 0) stop("No .xlsx found. Put your data file in: ", file.path(ROOT, "data"), call. = FALSE)
  data_file <- found[order(file.mtime(found), decreasing = TRUE)][1]
}
if (!file.exists(data_file)) stop("Data file not found: ", data_file, call. = FALSE)
message("Using data file: ", data_file)

out_dir <- file.path(ROOT, "outputs", RUN_DATE)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out_file <- function(name, ext) file.path(out_dir, sprintf("%s_%s.%s", name, RUN_DATE, ext))


# ---- Step 1: read the sheet into one row per well ----------------------------
sheet <- as.matrix(read_excel(data_file, col_names = FALSE, col_types = "text", .name_repair = "minimal"))
nums  <- suppressWarnings(matrix(as.numeric(sheet), nrow(sheet)))

# a compound title row = text in column 1, nothing in column 2, column 1 not a number
title_rows <- which(!is.na(sheet[, 1]) & is.na(sheet[, 2]) & is.na(nums[, 1]))
if (length(title_rows) == 0) stop("No compound title rows found - check the sheet layout.", call. = FALSE)

records <- list()
for (tr in title_rows) {
  compound <- trimws(sheet[tr, 1])
  r <- tr + 2                                                    # skip the header row
  while (r <= nrow(sheet) && !is.na(nums[r, 1])) {
    for (cl in names(REPLICATE_COLUMNS)) {
      cols <- REPLICATE_COLUMNS[[cl]]
      records[[length(records) + 1]] <- data.frame(
        compound = compound, cell_line = cl, conc = nums[r, 1],
        replicate = seq_along(cols), signal = nums[r, cols])
    }
    r <- r + 1
  }
}
wells <- bind_rows(records)

unknown <- setdiff(unique(wells$compound), COMPOUNDS)
if (length(unknown))
  warning("Compound titles not in COMPOUNDS (ignored): ", paste(unknown, collapse = ", "), call. = FALSE)
wells <- wells |>
  filter(compound %in% COMPOUNDS) |>
  mutate(compound = factor(compound, COMPOUNDS), cell_line = factor(cell_line, CELL_LINES))
if (nrow(wells) == 0) stop("No wells read. Compound titles must match COMPOUNDS at the top of this script.", call. = FALSE)


# ---- Step 2: % viability and % inhibition ------------------------------------
# Reference (= 100 % viability) per compound x cell line: mean of the 0 ug/ml wells;
# if the block has none, the mean of the N_LOW_REF lowest concentrations (an approximation).
wells <- wells |>
  group_by(compound, cell_line) |>
  mutate(
    reference = if (any(conc == 0)) mean(signal[conc == 0])
                else mean(signal[conc %in% head(sort(unique(conc)), N_LOW_REF)]),
    reference_type = if (any(conc == 0)) "untreated control (0 ug/ml)"
                     else sprintf("mean of %d lowest concentrations", N_LOW_REF)) |>
  ungroup() |>
  mutate(viability  = signal / reference * 100,
         inhibition = 100 - viability)

write.csv(arrange(wells, compound, cell_line, desc(conc), replicate),
          out_file("inhibition_per_well", "csv"), row.names = FALSE)


# ---- Step 3: mean +/- SD/SEM of % inhibition per concentration ---------------
# 0 ug/ml is dropped from the summary/plot because log10(0) is undefined.
summary_tbl <- wells |>
  filter(conc > 0) |>
  group_by(compound, cell_line, conc) |>
  summarise(n = n(), mean_inhibition = mean(inhibition), sd = sd(inhibition),
            sem = sd(inhibition) / sqrt(n()), .groups = "drop") |>
  mutate(log10_conc = log10(conc))

write.csv(summary_tbl, out_file("inhibition_summary", "csv"), row.names = FALSE)


# ---- Step 4: fit a 4-parameter log-logistic curve per compound x cell line ----
# Fitted on % inhibition of the individual wells, including 0 ug/ml (top/bottom estimated freely).
fit_block <- function(d) {
  tryCatch(suppressWarnings(drm(inhibition ~ conc, data = d,
                                fct = LL.4(names = c("hill", "bottom", "top", "ec50")))),
           error = function(e) NULL)
}

blocks <- wells |> group_by(compound, cell_line) |> group_keys()
curve_rows <- list(); ic50_rows <- list()

for (i in seq_len(nrow(blocks))) {
  d <- wells[wells$compound == blocks$compound[i] & wells$cell_line == blocks$cell_line[i], ]
  positive  <- d$conc[d$conc > 0]
  max_conc  <- max(positive); min_conc <- min(positive)
  inh_at_max <- mean(d$inhibition[d$conc == max_conc])
  model <- fit_block(d)

  ic50 <- NA_real_; status <- "fit failed"
  if (!is.null(model)) {
    curve_rows[[length(curve_rows) + 1]] <- {
      g <- exp(seq(log(min_conc / 2), log(max_conc), length.out = 200))
      data.frame(compound = blocks$compound[i], cell_line = blocks$cell_line[i],
                 conc = g, log10_conc = log10(g), inhibition = predict(model, data.frame(conc = g)))
    }
    # IC50 = dose giving 50 % inhibition (absolute); only reported inside the tested range
    est <- tryCatch(suppressWarnings(ED(model, 50, type = "absolute", interval = "none", display = FALSE)[1, 1]),
                    error = function(e) NA_real_)
    if (inh_at_max < 50) {
      status <- "> max tested"
    } else if (is.finite(est) && est >= min_conc && est <= max_conc) {
      ic50 <- est; status <- "estimated"
    } else {
      status <- "outside tested range"
    }
  } else if (inh_at_max < 50) {
    status <- "> max tested"
  }
  ic50_rows[[length(ic50_rows) + 1]] <- data.frame(
    compound = blocks$compound[i], cell_line = blocks$cell_line[i],
    ic50_ug_per_ml = ic50, status = status, max_conc_tested = max_conc,
    inhibition_at_max_conc = inh_at_max)
}

curves   <- bind_rows(curve_rows)
ic50_tbl <- bind_rows(ic50_rows)
write.csv(ic50_tbl, out_file("inhibition_ic50", "csv"), row.names = FALSE)

# series with no fitted curve: join the means with a dotted line so they stay visible
fitted_keys <- unique(paste(curves$compound, curves$cell_line))
unfitted <- summary_tbl |> filter(!paste(compound, cell_line) %in% fitted_keys) |>
  arrange(compound, cell_line, conc)
markers <- ic50_tbl |> filter(status == "estimated") |> mutate(log10_conc = log10(ic50_ug_per_ml))


# ---- Step 5: plot -------------------------------------------------------------
short <- c(Doxorubicin = "Doxorubicin", Mitoxantrone = "Mitoxantrone",
           `Plant Aqueous Fraction` = "Aqueous fraction",
           `Plant Ethyl Acetate Fraction` = "Ethyl acetate fraction",
           `Plant Chloroform Fraction` = "Chloroform fraction")
COL <- c(Vero = "#257de0", KAIMRC1 = "#f47230", `MCF-10A` = "#00b894")
SHP <- c(Vero = 15, KAIMRC1 = 16, `MCF-10A` = 17)

p <- ggplot() +
  geom_hline(yintercept = 50, linetype = "22", colour = "#9c9c9c", linewidth = 0.4) +
  geom_line(data = curves, aes(log10_conc, inhibition, colour = cell_line), linewidth = 0.8) +
  geom_line(data = unfitted, aes(log10_conc, mean_inhibition, colour = cell_line),
            linewidth = 0.6, linetype = "13") +
  geom_errorbar(data = summary_tbl,
                aes(log10_conc, ymin = mean_inhibition - sem, ymax = mean_inhibition + sem, colour = cell_line),
                width = 0.05, linewidth = 0.4) +
  geom_point(data = summary_tbl, aes(log10_conc, mean_inhibition, colour = cell_line, shape = cell_line), size = 2) +
  geom_point(data = markers, aes(log10_conc, 50, colour = cell_line),
             shape = 4, size = 3, stroke = 1, show.legend = FALSE) +
  scale_colour_manual(values = COL, name = NULL) + scale_shape_manual(values = SHP, name = NULL) +
  scale_y_continuous(breaks = seq(-20, 100, 20)) +
  facet_wrap(~ compound, scales = "free_x", ncol = 2, labeller = as_labeller(short)) +
  labs(title = "Percentage inhibition vs log concentration",
       subtitle = paste0("Inhibition = 100 − % viability. Mean ± SEM with fitted 4-parameter curve; ",
                         "× on the dashed 50% line = estimated IC50;\ndotted = no curve fitted"),
       x = "log10 concentration (µg/ml)", y = "Inhibition (%)") +
  theme_minimal(base_size = 11) +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        panel.grid.minor = element_blank(), legend.position = "bottom",
        strip.text = element_text(face = "bold", hjust = 0), plot.title = element_text(face = "bold"))

png_path <- out_file("inhibition_vs_log_conc", "png")
ggsave(png_path, p, width = 10, height = 10, dpi = 200)

message("Wrote to ", out_dir, ":\n  ", paste(basename(c(
  out_file("inhibition_per_well", "csv"), out_file("inhibition_summary", "csv"),
  out_file("inhibition_ic50", "csv"), png_path)), collapse = "\n  "))
print(as.data.frame(ic50_tbl |> mutate(ic50_ug_per_ml = signif(ic50_ug_per_ml, 4),
                                       inhibition_at_max_conc = round(inhibition_at_max_conc, 1))))
