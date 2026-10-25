#!/usr/bin/env bash
# Download the large simulation tables (not in git) into nullgeneticloss/tmp/ and the repo root.
# ZENODO_RECORD is a placeholder until the deposit exists (PI to create; see README, "Large files").
set -euo pipefail
cd "$(dirname "$0")/../.."          # repo root (script lives in nullgeneticloss/scripts/)
ZENODO_RECORD="${ZENODO_RECORD:-XXXXXXX}"      # numeric record id
BASE="https://zenodo.org/records/${ZENODO_RECORD}/files"
FILES=(
  micro_sweep_Ne100.csv.gz micro_sweep_Ne500.csv.gz micro_sweep_Ne2000.csv.gz micro_sweep_Ne10000.csv.gz
  msprime_matched_Ne500.csv.gz msprime_matched_Ne2000.csv.gz msprime_matched_Ne10000.csv.gz
  micro_stable_all_reps60.tar.gz msprime_results.tar.gz row_posterior_grid.csv.gz
)
mkdir -p nullgeneticloss/tmp
for f in "${FILES[@]}"; do
  curl -L --fail -o "nullgeneticloss/tmp/$f" "${BASE}/${f}?download=1"
  case "$f" in
    *.tar.gz) tar -xzf "nullgeneticloss/tmp/$f" -C nullgeneticloss/tmp && rm "nullgeneticloss/tmp/$f";;
    *.csv.gz) gunzip -f "nullgeneticloss/tmp/$f";;
  esac
done
curl -L --fail -o pi_grid_simulation_results_realistic_loci.csv.gz "${BASE}/pi_grid_simulation_results_realistic_loci.csv.gz?download=1"
gunzip -f pi_grid_simulation_results_realistic_loci.csv.gz
( cd nullgeneticloss/tmp && shasum -a 256 -c ../scripts/SHA256SUMS.txt )   # checksums ship in git
echo "a6d781dfa06821865dd1943fe006879a97a73ada4e5930d22826be80d53937da  pi_grid_simulation_results_realistic_loci.csv" | shasum -a 256 -c -
