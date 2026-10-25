#!/usr/bin/env bash
# Reproduce the supplement, the mathematical appendix and (optionally) the simulations.
#   ./reproduce.sh            knit supplement + appendix from the cached objects in tmp/ (~100 s; Text S8 is part of the supplement)
#   ./reproduce.sh --download fetch the large simulation tables from Zenodo (see README)
#   ./reproduce.sh --sims     re-run the msprime simulations and aggregation (many hours, ~10 cores)
set -euo pipefail
cd "$(dirname "$0")"

need() { command -v "$1" >/dev/null 2>&1 || { echo "ERROR: '$1' not found on PATH"; exit 1; }; }
need Rscript; need pandoc; need xelatex
TNR="/System/Library/Fonts/Supplemental/Times New Roman.ttf"
[ -f "$TNR" ] || echo "WARNING: $TNR not found. The supplement calls font_add() with this macOS path; edit the setup chunk on Linux/Windows."

Rscript install_packages.R

render() { Rscript -e "rmarkdown::render('$1', output_format='pdf_document')"; }

DO_DL=0; DO_SIMS=0
for a in "$@"; do
  case "$a" in
    --download) DO_DL=1;; --sims) DO_SIMS=1;;
    *) echo "unknown option $a"; exit 1;;
  esac
done

if [ $DO_DL -eq 1 ]; then bash nullgeneticloss/scripts/download_sim_data.sh; fi

if [ $DO_SIMS -eq 1 ]; then
  PY="${PYTHON:-python3}"      # needs msprime 1.4.2; see requirements.txt
  cd nullgeneticloss
  for NE in 100 500 2000 10000; do
    $PY scripts/sim_msprime_micro.py --ne_grid "$NE" --n_reps 15 --output "tmp/micro_sweep_Ne${NE}.csv" &
  done; wait
  # stable-population replicates (60 per row per Ne) for the per-row null and tails (R/11, R/12)
  for NE in 100 500 2000 10000; do
    $PY scripts/sim_msprime_micro.py --ne_grid "$NE" --change_grid 0 --n_reps 60 --output "tmp/micro_stable_Ne${NE}_reps60.csv" &
  done; wait
  for NE in 500 2000 10000; do
    $PY scripts/sim_msprime_matched.py --ne_grid "$NE" --n_reps 15 --output "tmp/msprime_matched_Ne${NE}.csv" &
  done; wait
  # SEE nullgeneticloss/CHECKPOINT.md for the exact arguments used for the reported runs
  $PY scripts/sim_smm_allele_count_variance.py     # allele-count variance under SMM vs IAM (R/04b)
  # 08_aggregate_micro.R is superseded by 13_aggregate_micro_matched.R and is not run here.
  for s in 01_shaw_structure 02_analytical_null 04_power_analysis 04b_power_count_metrics \
           05_simulated_metaanalysis 06_aggregate_msprime 07_aggregate_matched 09_micro_sim_vs_obs \
           10_row_level_inversion 10b_row_level_inversion_sensitivity 10c_noise_floor_stats \
           11_smm_perrow_null_tails 12_mcmc_null_stable 13_aggregate_micro_matched 14_mcmc_isoline_clean; do
    Rscript "R/${s}.R"
  done
  cd ..
fi

render Response-GlobalMetaAnalysisGenetics.Rmd
render Response-Mathematical-Appendix.Rmd
echo "Done: Response-GlobalMetaAnalysisGenetics.pdf  Response-Mathematical-Appendix.pdf"
