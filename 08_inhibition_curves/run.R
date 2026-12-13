# Analysis 8: percentage inhibition (y) vs log10 concentration (x). Inhibition = 100 - % viability.
.f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(.f)), "..", "R", "script_root.R"))
suppressPackageStartupMessages(library(ggplot2))

latest <- function(analysis, name) {
  f <- Sys.glob(file.path(OUT_DIR, sprintf("%s_%s_*.csv", analysis, name)))
  if (!length(f)) stop("Missing output ", analysis, "_", name, " - run that analysis first.")
  read.csv(sort(f, decreasing = TRUE)[1], check.names = FALSE)
}
fix <- function(d) { d$compound <- factor(d$compound, COMPOUND_ORDER); d$cell_line <- factor(d$cell_line, CELLS); d }
stats  <- fix(latest("02", "replicate_stats")) |> filter(conc > 0) |>
  mutate(inhibition = 100 - mean_viability, x = log10(conc))
curves <- fix(latest("03", "fitted_curves")) |> mutate(inhibition = 100 - fitted_viability, x = log10(conc))
fitted_keys <- unique(paste(curves$compound, curves$cell_line))
nofit <- stats |> filter(!paste(compound, cell_line) %in% fitted_keys) |> arrange(compound, cell_line, x)
ic <- fix(latest("04", "ic50_with_ci")) |> filter(status == "estimated") |> mutate(x = log10(ic50))
write_out(stats |> dplyr::select(compound, cell_line, conc, log10_conc = x, mean_inhibition = inhibition, sem = sem_viability),
          "08", "inhibition_points")

short <- c(Doxorubicin = "Doxorubicin", Mitoxantrone = "Mitoxantrone", `Plant Aqueous Fraction` = "Aqueous fraction",
           `Plant Ethyl Acetate Fraction` = "Ethyl acetate fraction", `Plant Chloroform Fraction` = "Chloroform fraction")
COL <- c(Vero = "#257de0", KAIMRC1 = "#f47230", `MCF-10A` = "#00b894")   # validated categorical slots 1-3
SHP <- c(Vero = 15, KAIMRC1 = 16, `MCF-10A` = 17)                        # shape = secondary encoding

p <- ggplot() +
  geom_hline(yintercept = 50, linetype = "22", colour = "#9c9c9c", linewidth = 0.4) +
  geom_line(data = curves, aes(x, inhibition, colour = cell_line), linewidth = 0.8) +
  geom_line(data = nofit, aes(x, inhibition, colour = cell_line), linewidth = 0.6, linetype = "13") +
  geom_errorbar(data = stats, aes(x, ymin = inhibition - sem_viability, ymax = inhibition + sem_viability, colour = cell_line), width = 0.05, linewidth = 0.4) +
  geom_point(data = stats, aes(x, inhibition, colour = cell_line, shape = cell_line), size = 2) +
  geom_point(data = ic, aes(x, 50, colour = cell_line), shape = 4, size = 3, stroke = 1, show.legend = FALSE) +
  scale_colour_manual(values = COL, name = NULL) + scale_shape_manual(values = SHP, name = NULL) +
  scale_y_continuous(breaks = seq(-20, 100, 20)) +
  facet_wrap(~ compound, scales = "free_x", ncol = 2, labeller = as_labeller(short)) +
  labs(title = "Percentage inhibition vs log concentration",
       subtitle = "Inhibition = 100 − % viability. Mean ± SEM with fitted 4-parameter curve; × on the dashed 50% line = estimated IC50;\ndotted = no curve fitted",
       x = "log10 concentration (µg/ml)", y = "Inhibition (%)") +
  theme_minimal(base_size = 11) + theme(
    plot.background = element_rect(fill = "white", colour = NA), text = element_text(colour = "#191919"),
    axis.text = element_text(colour = "#666666"), panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "#ececec", linewidth = 0.3), legend.position = "bottom",
    strip.text = element_text(face = "bold", hjust = 0), plot.title = element_text(face = "bold"))
f <- out_path("08", "inhibition_vs_log_conc", "png"); ggsave(f, p, width = 10, height = 10, dpi = 200); message("wrote ", f)
