#!/usr/bin/env bash
# Re-run every analysis in order. Needs R with: readxl dplyr tidyr drc ggplot2 (see environment.yml).
# Usage: RSCRIPT=/path/to/Rscript ./run_all.sh
set -euo pipefail
cd "$(dirname "$0")"
RSCRIPT="${RSCRIPT:-Rscript}"
for d in 01_percent_viability 02_replicate_stats 03_dose_response_fits 04_ic50_ci \
         05_selectivity_index 06_comparisons 07_plots 08_inhibition_curves; do
  echo "== $d"; "$RSCRIPT" "$d/run.R"
done
