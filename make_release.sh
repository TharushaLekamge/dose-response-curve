#!/usr/bin/env bash
# Build release/dose-response-analysis-<version>.zip containing code only (no data, no old outputs).
set -euo pipefail
cd "$(dirname "$0")"
V="${1:-$(date +%Y.%m.%d)}"; N="dose-response-analysis-$V"
rm -rf "release/$N"; mkdir -p "release/$N/data" "release/$N/outputs"
cp -r 0*_*/ R README.md RESULTS.md analysis_plan.md environment.yml run_all.R run_all.sh install_packages.R percentage_inhibition.R "release/$N/"
cp data/README.txt "release/$N/data/"; touch "release/$N/outputs/.gitkeep"
(cd release && rm -f "$N.zip" && zip -qr "$N.zip" "$N") && echo "built release/$N.zip"
