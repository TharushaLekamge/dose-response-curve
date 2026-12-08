# Results: plant fractions vs doxorubicin and mitoxantrone

Question: which plant fraction has the best anticancer properties, compared with two reference drugs?
Cancer line: KAIMRC1. Normal comparators: MCF-10A (primary), Vero (secondary, not described in the methods).
Analysis date: 2026-12-08. All numbers come from `outputs/` (files tagged with the date); code in the numbered folders.

## Summary
**Ethyl acetate looks like the best fraction, but its potency is poorly pinned down, and no fraction approaches the drugs in potency.**

## IC50 and selectivity (KAIMRC1)
IC50 in µg/ml (absolute: concentration giving 50% viability), 95% CI in brackets. Selectivity index (SI) = IC50(normal) / IC50(KAIMRC1).

| Compound | KAIMRC1 IC50 | MCF-10A IC50 | SI vs MCF-10A | SI vs Vero |
|---|---|---|---|---|
| Doxorubicin | 1.34 (1.1-1.6) | 1.02 | 0.76 (0.61-0.94) | 1.40 (0.93-2.1) |
| Mitoxantrone | 1.45 (0.3-7.6) | 1.51 | 1.04 (0.2-5.2) | 4.0 (0.6-26) |
| Ethyl acetate fraction | 20.5 (0.5-774) | not reached by 100 | > 4.9 | > 4.9 |
| Chloroform fraction | 48.5 (31-76) | not reached by 90 | > 1.9 | 1.6 (Vero IC50 77) |
| Aqueous fraction | 107 (0.8-14,700) | not reached by 150 | > 1.4 | > 1.4 |

"Not reached" = mean viability at the highest tested concentration is still above 50%, so SI is a lower bound only.

## Findings
- **Drugs:** both are non-selective (SI about 1). Doxorubicin is slightly more toxic to normal MCF-10A cells than to KAIMRC1 (SI < 1).
- **Fractions vs drugs:** fractions are roughly 15-75 times less potent. They appear more selective, because MCF-10A is still above 50% viability at the highest dose.
- **Ethyl acetate:** lowest fraction IC50 in KAIMRC1 (about 15% viability at 100 µg/ml); no effect in Vero at 100 µg/ml. A model-free interpolated IC50 (about 28 µg/ml) agrees with the fit.
- **Chloroform:** the only fraction whose IC50 differs significantly from the drugs (about 30-fold higher than both, Holm-adjusted p < 0.001). Less clearly selective: at 90 µg/ml it reduces viability in all three lines (Vero 13%, KAIMRC1 10%, MCF-10A 55%), with a very steep drop between 45 and 90 µg/ml.
- **Aqueous:** essentially inactive.
- **Cell-line differences:** curves differ between cell lines for every compound (extra-sum-of-squares F-test; the test could not be fitted for ethyl acetate). Tukey comparisons show KAIMRC1 differs from MCF-10A for ethyl acetate and aqueous.

## Caveats
- Ethyl acetate and aqueous IC50s are poorly determined (CIs span more than 100-fold; few doses in the transition region). More doses between 10 and 100 µg/ml would settle the ranking.
- The fractions have no 0 µg/ml control. 100% viability was set to the mean of the two lowest concentrations (assumption; `N_LOW_REF` in `R/common.R`).
- Duplicated values: the KAIMRC1 control triplet is identical for doxorubicin and mitoxantrone, and one MCF-10A triplet (0.8128/0.8223/0.9588) appears twice. This looks like a shared/copied control; confirm with whoever ran the assay (`outputs/02_duplicated_triplets_qc_*`).
- Vero is not in the methods, so it is treated as a secondary comparator only.
- The signal values (0.1-2.0) look more like absorbance than CellTiter-Glo luminescence; check whether they were scaled.
- The assay is a 24 h ATP readout, so "reduced viability" is the safer wording than "cytotoxicity".
- Delta-method confidence intervals on steep or shallow fits are approximate (e.g. Vero chloroform CI could not be computed).

## Where to look
- `outputs/04_ic50_with_ci_*.csv`: IC50 table with status and CI notes
- `outputs/05_selectivity_index_*.csv`: SI table
- `outputs/06_*`: pairwise IC50 ratios, ANOVA/Tukey, curve F-tests, interpolated IC50
- `outputs/07_*.png`: dose-response curves, IC50 plot, SI plot, viability heatmap
- `README.md`: how to rerun everything (`./run_all.sh`)
