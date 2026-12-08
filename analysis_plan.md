# Analysis Plan: plant_results.xlsx

## Data overview
- Single sheet, five dose series (concentrations in µg/ml, ~12 two-fold dilutions each):
  - Doxorubicin and Mitoxantrone (positive controls)
  - Plant Aqueous, Ethyl Acetate and Chloroform fractions
- Cell lines: Vero, KAIMRC1, MCF-10A, 3 replicate columns each.
- Plant fraction blocks: only Vero columns confirmed so far; KAIMRC1 and MCF-10A not verified.

## Methodology (from the paper)
- **Assay:** CellTiter-Glo (ATP-based luminescence), not MTT. Values are luminescence readings, not absorbance/OD.
- **Exposure:** 24 h, white 96-well plates, read on an Envision plate reader.
- **KAIMRC1:** primary-derived, immortalized human breast carcinoma line (cancer).
- **MCF-10A:** non-tumorigenic human breast epithelial line (normal comparator).
- **Vero:** not mentioned in the methods.
- The viability formula in the text is incomplete ("Percentage (REF)").

## Planned analyses
1. **Percent viability:** `signal / mean(untreated 0 µg/ml control) × 100`, with blank subtraction if cell-free wells exist.
2. **Replicate statistics:** mean, SD, SEM and %CV per concentration; flag noisy wells.
3. **Dose-response curves:** 4-parameter logistic (Hill) fit on log10(concentration), per compound and cell line.
4. **IC50 with 95% CIs:** also Hill slope and top/bottom plateaus. Report ">max concentration" when 50% is not reached.
5. **Selectivity index:** SI = IC50(MCF-10A) / IC50(KAIMRC1) as the primary index; Vero as a secondary comparator if retained. Doxorubicin and Mitoxantrone give the benchmark.
6. **Comparisons:** IC50 across fractions and against the drugs (extra-sum-of-squares F-test or CI overlap); cell-line sensitivity within each compound (ANOVA with post-hoc test).
7. **Plots:** curves with error bars, IC50 bar chart, viability heatmap.

## Interpretation notes
- 24 h ATP readout cannot distinguish cytostatic effects from cell death. Describe results as "reduced viability (ATP)" rather than "cytotoxicity".
- Doxorubicin and mitoxantrone strongly affect cell metabolism, which may shift ATP readings.
- Some plant-fraction signals exceed the control (~1.7-2.0 vs ~1.4-1.6). Flag any point above 100% as possible real stimulation or assay interference rather than assuming noise.

## Data issues (revised after running the analysis)
- **Concentration order is fine.** An earlier note claimed the dilution series was out of order; that was a display artefact (scientific notation such as 8.68E-2 was truncated). Concentrations are monotonic two-fold series.
- **All three cell lines are present for every plant fraction** (earlier note said only Vero was confirmed).
- **No 0 ug/ml control for the plant fractions.** The reference (100%) is the mean of the 2 lowest concentrations (`N_LOW_REF` in `R/common.R`).
- **Duplicated values:** the KAIMRC1 control triplet is identical for doxorubicin and mitoxantrone; the MCF-10A triplet 0.8128/0.8223/0.9588 appears as both the doxorubicin control and the lowest ethyl acetate concentration (outputs/02_duplicated_triplets_qc).
- **Plateau:** several fractions never reach 50% viability in some cell lines (IC50 reported as "> max tested").
- **Noisy wells:** see outputs/02_replicate_stats (CV > 20% and replicate outlier flags).

## Open questions
- Is Vero part of this study, or is it leftover/extra data? Which cell lines were tested with the plant fractions?
- Are there blank (no-cell) wells anywhere?
- What is the viability formula from the paper (the "REF")?
