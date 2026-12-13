# =============================================================================
# Analysis 2: replicate statistics + QC flags
# =============================================================================

# ---- Setup: locate and load the shared helpers ------------------------------
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_path)), "..", "R", "script_root.R"))


# ---- Step 1: load per-well viability ----------------------------------------
viability_data <- load_viability()


# ---- Step 2: summarise the replicates at each concentration -----------------
# ASSUMPTION [A14]: SEM = SD / sqrt(n), treating the n wells as independent replicates.
# ASSUMPTION [A15]: QC thresholds are conventional, not statistically derived.
# QC flags:
#   CV (coefficient of variation) of the raw signal above 20%
#   any replicate more than 30% away from the group median
replicate_stats <- viability_data |>
  group_by(compound, cell_line, conc, dilution_step) |>
  summarise(
    n                       = n(),
    mean_signal             = mean(signal),
    sd_signal               = sd(signal),
    mean_viability          = mean(viability),
    sd_viability            = sd(viability),
    sem_viability           = sd(viability) / sqrt(n()),
    cv_percent              = 100 * sd(signal) / mean(signal),
    max_dev_from_median_pct = 100 * max(abs(signal - median(signal))) / median(signal),
    .groups = "drop"
  ) |>
  mutate(flag_cv_gt20           = cv_percent > 20,
         flag_replicate_outlier = max_dev_from_median_pct > 30)

write_out(replicate_stats |> arrange(compound, cell_line, desc(conc)),
          "02", "replicate_stats")


# ---- Step 3: QC check for identical triplets in more than one place ---------
# (identical raw values in several blocks can mean copied / shared controls)
# ASSUMPTION [A16]: genuine measurements would not repeat exactly, so identical
# triplets are flagged for manual review (they are flagged, not removed).
triplet_keys <- viability_data |>
  arrange(compound, cell_line, conc, replicate) |>
  group_by(compound, cell_line, conc) |>
  summarise(key = paste(signal, collapse = "|"), .groups = "drop")

duplicated_triplets <- triplet_keys |>
  group_by(key) |>
  filter(n() > 1) |>
  arrange(key) |>
  ungroup()

write_out(duplicated_triplets, "02", "duplicated_triplets_qc")


# ---- Step 4: report the QC counts -------------------------------------------
message(sum(replicate_stats$flag_cv_gt20), " of ", nrow(replicate_stats),
        " concentration groups have CV > 20%; ",
        sum(replicate_stats$flag_replicate_outlier),
        " have a replicate >30% from the median.")
message(nrow(duplicated_triplets), " triplets are duplicated across blocks (see QC file).")
