# Dose-response analysis of plant_results.xlsx

Goal: decide which plant fraction (aqueous, ethyl acetate, chloroform) has the best anticancer
activity, using doxorubicin and mitoxantrone as reference drugs.
Cancer line = KAIMRC1; normal comparators = MCF-10A (primary) and Vero (secondary).

## Run (any laptop: Windows, macOS, Linux)
1. Install R (https://cran.r-project.org) - RStudio optional.
2. Put your Excel file (any name, `.xlsx`) in the **`data/`** folder. It is picked up automatically.
3. One-time: `Rscript install_packages.R` (installs readxl, dplyr, tidyr, drc, ggplot2).
4. `Rscript run_all.R` (or open `run_all.R` in RStudio and click Source).

Results appear in `outputs/`. Single analyses can be run alone, e.g. `Rscript 03_dose_response_fits/run.R`
(analyses 7-8 need the earlier ones to have run). Conda users: `conda env create -f environment.yml`.
On Linux/macOS `./run_all.sh` also works.

Each numbered folder holds one analysis (`run.R`); shared code is in `R/common.R`.
Outputs go to `outputs/`, named `<analysis>_<name>_<YYYY-MM-DD>.<ext>`.

| Folder | Analysis |
|---|---|
| 01_percent_viability | signal / reference x 100 (0 ug/ml control; if absent, mean of 2 lowest concentrations) |
| 02_replicate_stats | mean, SD, SEM, %CV, outlier flags, duplicated-triplet QC |
| 03_dose_response_fits | 4-parameter log-logistic fits per compound x cell line |
| 04_ic50_ci | absolute IC50 (50% of reference) with log-scale 95% CI |
| 05_selectivity_index | IC50(normal)/IC50(KAIMRC1), with lower bounds when not reached |
| 06_comparisons | pairwise IC50 ratios, ANOVA/Tukey by cell line, curve F-tests, interpolated IC50 |
| 07_plots | curves, IC50 plot, SI plot, viability heatmap |
| 08_inhibition_curves | % inhibition (100 - viability) vs log10 concentration |
