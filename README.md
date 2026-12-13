# Dose-response analysis of plant_results.xlsx

Goal: decide which plant fraction (aqueous, ethyl acetate, chloroform) has the best anticancer
activity, using doxorubicin and mitoxantrone as reference drugs.
Cancer line = KAIMRC1; normal comparators = MCF-10A (primary) and Vero (secondary).

## Run (any laptop: Windows, macOS, Linux)
1. Install R (https://cran.r-project.org) - RStudio optional.
2. Put your Excel file (any name, `.xlsx`) in the **`data/`** folder. It is picked up automatically.
3. One-time: `Rscript install_packages.R` (installs readxl, dplyr, tidyr, drc, ggplot2).
4. `Rscript run_all.R` (or open `run_all.R` in RStudio and click Source).

Results appear in `outputs/<date>/` (one folder per run date). Single analyses can be run alone, e.g. `Rscript 03_dose_response_fits/run.R`
(analyses 7-8 need the earlier ones to have run). Conda users: `conda env create -f environment.yml`.
For just the percentage-inhibition analysis there is one standalone script that needs nothing else
(no other scripts or outputs): `Rscript percentage_inhibition.R` (reads the `.xlsx` in `data/`, or pass a path:
`Rscript percentage_inhibition.R my_file.xlsx`). It writes per-well inhibition, a mean/SD/SEM summary, IC50s and the
plot to `outputs/<date>/`.
On Linux/macOS `./run_all.sh` also works.

Each numbered folder holds one analysis (`run.R`); code shared by analyses 1-6 is in `R/common.R`.
The graph scripts (`07_plots/run.R`, `08_inhibition_curves/run.R`) and `percentage_inhibition.R` are self-contained:
each can be read and reviewed as a single file. 07 and 08 read the CSV results of the earlier analyses, so run those first.
Outputs go to `outputs/<YYYY-MM-DD>/`, named `<analysis>_<name>_<YYYY-MM-DD>.<ext>`; the graph scripts read the newest
results found in any date folder.

## What is in the repository

Only code and documentation are tracked in git. **Your data and the results are not**: `data/*` (except `data/README.txt`)
and `outputs/` are git-ignored, so they stay on your machine. `RESULTS.md` is a written summary of one earlier run
(2026-12-08), kept as an example; regenerate the numbers by running the pipeline on your own data.
`make_release.sh` builds a code-only zip in `release/` (also git-ignored).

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

## Assumptions

Every assumption below is also marked in the code as `ASSUMPTION [A#]` (search for the tag).

**Input data**

| # | Assumption | Where |
|---|---|---|
| A1 | The sheet follows the expected layout (compound title row, header row, then concentration + 3 columns per cell line: Vero, KAIMRC1, MCF-10A). Compound names must match `COMPOUND_ORDER`; others become NA. | `R/common.R` `read_long` |
| A2 | Concentrations are in ug/ml; a concentration of 0 is an untreated control. | `read_long` |
| A3 | The 3 columns per cell line are true, independent replicates. | `read_long` |
| A6 | Dilution step 1 is the highest concentration of each compound; all cell lines of a compound share one concentration series. | `read_long` |
| A7 | If several `.xlsx` files are in `data/`, the newest is the intended input. | `find_data_file` |

**Viability and inhibition**

| # | Assumption | Where |
|---|---|---|
| A4 | Signal is proportional to the number of viable cells; the reference signal is 100% viability. There is no blank/background subtraction. | `add_viability` |
| A5 | With no 0 ug/ml control, the mean of the 2 lowest concentrations is taken as 100% (they are assumed to have negligible effect; if they do act, inhibition is underestimated). | `N_LOW_REF` |
| A27 | Inhibition = 100 - viability, relative to the same reference. It can be negative or exceed 100. | `08_inhibition_curves` |

**Curve fitting and IC50**

| # | Assumption | Where |
|---|---|---|
| A8 | Viability follows a 4-parameter log-logistic curve; bottom and top are estimated freely (not fixed at 0 and 100). | `fit_one` |
| A9 | Individual wells are fitted with independent, normal, constant-variance errors. | `fit_one` |
| A10 | Absolute IC50 = concentration giving 50% viability; relative EC50 = halfway between fitted top and bottom. | `ed_row` |
| A11 | 95% CIs use the delta method on the log scale with a t-distribution on residual df. | `ed_row` |
| A12 | IC50 is reported only inside the tested range (no extrapolation); otherwise "> max tested" / "outside tested range". | `ic50_summary` |
| A13 | Viability crosses 50% once, going up in concentration (`bracket_conc` uses the first crossing). | `ic50_summary` |
| A17 | 0 ug/ml controls are left out of log-axis curves and plots. | analyses 3, 7, 8 |
| A18 | A CI wider than 20-fold means the IC50 is "poorly determined" (a convention). | `04_ic50_ci` |

**Replicate QC**

| # | Assumption | Where |
|---|---|---|
| A14 | SEM = SD / sqrt(n), treating wells as independent. | `02_replicate_stats` |
| A15 | QC flags (CV > 20%, replicate > 30% from the median) are conventional thresholds. | `02_replicate_stats` |
| A16 | Identical triplets in different places are suspicious and flagged for review (not removed). | `02_replicate_stats` |

**Comparisons and selectivity**

| # | Assumption | Where |
|---|---|---|
| A19 | The normal-cell and KAIMRC1 IC50s are independent and log-normal; SI CI uses z = 1.96. | `05_selectivity_index` |
| A20 | When the normal-cell IC50 is above the highest dose, SI is reported as a lower bound (max tested dose / cancer IC50), without a CI. | `05_selectivity_index` |
| A21 | Pairwise IC50 ratios use independent, log-normal estimates and a z-test; Holm adjustment is within each cell line only. | `06_comparisons` (a) |
| A22 | ANOVA / Tukey assume normal, equal-variance residuals and independent wells; dilution step is treated as a factor comparable across cell lines. | `06_comparisons` (b) |
| A23 | The curve F-test compares one common curve with one curve per cell line, both 4-parameter log-logistic with normal, constant-variance errors. | `06_comparisons` (b) |
| A24 | The interpolated IC50 is linear in log concentration between the two bracketing means, with no uncertainty. | `06_comparisons` (c) |

**Plots**

| # | Assumption | Where |
|---|---|---|
| A25 | Viability above 150% is shown as 150% in the heatmap (display only). | `07_plots` |
| A26 | The "3 replicates" figure subtitle assumes n = 3 everywhere. | `07_plots` |
