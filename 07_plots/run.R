# Analysis 7: figures. Reads the outputs of analyses 2-5 (run those first; see run_all.sh).
.f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(.f)), "..", "R", "script_root.R"))
suppressPackageStartupMessages(library(ggplot2))

latest <- function(analysis, name) {
  f <- Sys.glob(file.path(OUT_DIR, sprintf("%s_%s_*.csv", analysis, name)))
  if (!length(f)) stop("Missing output ", analysis, "_", name, " - run that analysis first.")
  read.csv(sort(f, decreasing = TRUE)[1], check.names = FALSE)
}
stats <- latest("02", "replicate_stats"); curves <- latest("03", "fitted_curves")
ic <- latest("04", "ic50_with_ci");       si <- latest("05", "selectivity_index")
fix <- function(d) { d$compound <- factor(d$compound, COMPOUND_ORDER)
  if ("cell_line" %in% names(d)) d$cell_line <- factor(d$cell_line, CELLS); d }
stats <- fix(stats); curves <- fix(curves); ic <- fix(ic)
short <- c(Doxorubicin = "Doxorubicin", Mitoxantrone = "Mitoxantrone", `Plant Aqueous Fraction` = "Aqueous fraction",
           `Plant Ethyl Acetate Fraction` = "Ethyl acetate fraction", `Plant Chloroform Fraction` = "Chloroform fraction")

# Categorical slots 1-3 of the validated palette; shape is the secondary encoding (colour contrast < 3:1 for 2 slots).
COL <- c(Vero = "#257de0", KAIMRC1 = "#f47230", `MCF-10A` = "#00b894")
SHP <- c(Vero = 15, KAIMRC1 = 16, `MCF-10A` = 17)
TXT <- "#191919"; TXT2 <- "#666666"
th <- theme_minimal(base_size = 11) + theme(
  plot.background = element_rect(fill = "white", colour = NA), text = element_text(colour = TXT),
  axis.text = element_text(colour = TXT2), panel.grid.minor = element_blank(),
  panel.grid.major = element_line(colour = "#ececec", linewidth = 0.3),
  legend.position = "bottom", strip.text = element_text(face = "bold", hjust = 0), plot.title = element_text(face = "bold"))
save_png <- function(p, name, w, h) { f <- out_path("07", name, "png"); ggsave(f, p, width = w, height = h, dpi = 200); message("wrote ", f) }
scale_cl <- list(scale_colour_manual(values = COL, name = NULL), scale_shape_manual(values = SHP, name = NULL))

# 1. dose-response curves: mean +- SEM, fitted 4PL, 50% line (0 ug/ml controls are not on the log axis)
sd_ <- stats |> filter(conc > 0)
# series where no curve could be fitted: connect the means with a dotted line so they stay visible
fitted_keys <- unique(paste(curves$compound, curves$cell_line))
nofit <- sd_ |> filter(!paste(compound, cell_line) %in% fitted_keys) |> arrange(compound, cell_line, conc)
p1 <- ggplot() +
  geom_hline(yintercept = 50, linetype = "22", colour = "#9c9c9c", linewidth = 0.4) +
  geom_line(data = curves, aes(conc, fitted_viability, colour = cell_line), linewidth = 0.8) +
  geom_line(data = nofit, aes(conc, mean_viability, colour = cell_line), linewidth = 0.6, linetype = "13") +
  geom_errorbar(data = sd_, aes(conc, ymin = mean_viability - sem_viability, ymax = mean_viability + sem_viability, colour = cell_line), width = 0.06, linewidth = 0.4) +
  geom_point(data = sd_, aes(conc, mean_viability, colour = cell_line, shape = cell_line), size = 2) +
  scale_x_log10(labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE)) + scale_cl +
  facet_wrap(~ compound, scales = "free_x", ncol = 2, labeller = as_labeller(short)) +
  labs(title = "Dose-response curves by cell line", subtitle = "Mean ± SEM of 3 replicates with fitted 4-parameter log-logistic curve; dashed line = 50% viability;\ndotted = no curve could be fitted (means joined)",
       x = "Concentration (µg/ml, log scale)", y = "Viability (% of reference)") + th
save_png(p1, "dose_response_curves", 10, 10)

# 2. IC50 with 95% CI. Non-estimable IC50s (> max tested) are drawn as a hollow triangle at the top of the tested range.
ic$label <- short[as.character(ic$compound)]; ic$label <- factor(ic$label, unname(short))
est <- ic |> filter(status == "estimated"); gt <- ic |> filter(status == "> max tested")
pd <- position_dodge(width = 0.6)
p2 <- ggplot(ic, aes(label, colour = cell_line, shape = cell_line, group = cell_line)) +
  geom_linerange(data = est, aes(ymin = lower95, ymax = upper95), position = pd, linewidth = 0.6, na.rm = TRUE) +
  geom_point(data = est, aes(y = ic50), position = pd, size = 3, na.rm = TRUE) +
  geom_point(data = gt, aes(y = max_conc), position = pd, size = 3, shape = 2, stroke = 0.9) +
  scale_y_log10(labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE)) + coord_cartesian(ylim = c(0.3, 400)) + scale_cl +
  labs(title = "IC50 by compound and cell line", subtitle = "Filled = estimated IC50 with 95% CI (lines run off the plot where the CI exceeds the axis).\nHollow triangle = IC50 above the highest tested concentration (drawn at that concentration)",
       x = NULL, y = "IC50 (µg/ml, log scale)") + th + theme(axis.text.x = element_text(angle = 20, hjust = 1))
save_png(p2, "ic50_comparison", 9, 6)

# 3. selectivity index (normal / KAIMRC1); >1 means more potent against the cancer line
si$compound <- factor(short[si$compound], unname(short)); si$normal_cell_line <- factor(si$normal_cell_line, CELLS)
sp <- si |> filter(!is.na(SI))
p3 <- ggplot(sp, aes(compound, SI, colour = normal_cell_line, shape = normal_cell_line, group = normal_cell_line)) +
  geom_hline(yintercept = 1, colour = "#9c9c9c", linewidth = 0.4) +
  geom_linerange(aes(ymin = SI_lower95, ymax = SI_upper95), position = pd, linewidth = 0.6, na.rm = TRUE) +
  geom_point(aes(shape = ifelse(SI_type == "ratio", "ratio", "lb")), position = pd, size = 3) +
  scale_shape_manual(values = c(ratio = 16, lb = 2), labels = c(ratio = "SI (ratio)", lb = "SI lower bound"), name = NULL) +
  scale_colour_manual(values = COL, name = "Normal comparator") + scale_y_log10() +
  labs(title = "Selectivity index = IC50(normal cells) / IC50(KAIMRC1)", subtitle = "Above the line (SI > 1) = more potent against the cancer line. Triangles are lower bounds (normal-cell IC50 not reached).",
       x = NULL, y = "SI (log scale)") + th + theme(axis.text.x = element_text(angle = 20, hjust = 1))
save_png(p3, "selectivity_index", 9, 5.5)

# 4. heatmap of mean viability, columns = dilution step (1 = highest concentration)
p4 <- ggplot(stats, aes(factor(dilution_step), cell_line, fill = pmin(mean_viability, 150))) +
  geom_tile(colour = "white", linewidth = 0.8) +
  scale_fill_gradient(low = "#0e3d7e", high = "#cce3fd", limits = c(0, 150), name = "Viability (%)\n(capped at 150)") +
  facet_wrap(~ compound, ncol = 1, labeller = as_labeller(short)) + scale_y_discrete(limits = rev) +
  labs(title = "Mean viability across the dilution series", subtitle = "Step 1 = highest concentration; the drug series' last step is the 0 µg/ml control",
       x = "Dilution step", y = NULL) + th + theme(panel.grid = element_blank())
save_png(p4, "viability_heatmap", 9, 9)
