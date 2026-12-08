# Analysis 2: replicate statistics + QC flags
.f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(.f)), "..", "R", "script_root.R"))

v <- load_viability()
stats <- v |> group_by(compound, cell_line, conc, dilution_step) |>
  summarise(n = n(), mean_signal = mean(signal), sd_signal = sd(signal),
            mean_viability = mean(viability), sd_viability = sd(viability),
            sem_viability = sd(viability) / sqrt(n()),
            cv_percent = 100 * sd(signal) / mean(signal),
            max_dev_from_median_pct = 100 * max(abs(signal - median(signal))) / median(signal),
            .groups = "drop") |>
  mutate(flag_cv_gt20 = cv_percent > 20, flag_replicate_outlier = max_dev_from_median_pct > 30)
write_out(stats |> arrange(compound, cell_line, desc(conc)), "02", "replicate_stats")

# QC: identical triplets appearing in more than one place (copied/shared controls?)
trip <- v |> arrange(compound, cell_line, conc, replicate) |>
  group_by(compound, cell_line, conc) |>
  summarise(key = paste(signal, collapse = "|"), .groups = "drop")
dups <- trip |> group_by(key) |> filter(n() > 1) |> arrange(key) |> ungroup()
write_out(dups, "02", "duplicated_triplets_qc")

message(sum(stats$flag_cv_gt20), " of ", nrow(stats), " concentration groups have CV > 20%; ",
        sum(stats$flag_replicate_outlier), " have a replicate >30% from the median.")
message(nrow(dups), " triplets are duplicated across blocks (see QC file).")
