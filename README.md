# gendivmeta

Code, supplement and simulations for:

Exposito-Alonso M. *Signals of consistent genetic diversity decline are not yet observable in global meta-analysis.* A re-analysis of Shaw et al. 2025. Preprint: bioRxiv https://doi.org/10.1101/2025.08.01.663988 (please cite the preprint or its published version).

The response reanalyses Shaw et al., "Global meta-analysis shows action is needed to halt genetic diversity loss", *Nature* 638, 704-710 (2025), https://doi.org/10.1038/s41586-024-08458-x. All data and code needed to replicate the analyses in the response, the Supplementary Information and the Mathematical Appendix are in this repository or on Zenodo (see "Large files").

## What is where

| Path | Content |
|---|---|
| `Response-GlobalMetaAnalysisGenetics.Rmd` / `.pdf` | Supplementary Information, Texts S1-S8: S1 metric subset (pi and S), S2 temporal shift, S3 within-species consistency, S4 population-genetic interpretation (contraction scenarios 1a-2b, sampling noise, WFmoments), S5 increases in diversity, S6 LPI abundance averages, S7 limitations, S8 design-matched simulation of the Shaw et al. data (stepwise-mutation model, detection floor, per-row tails, Ewens power model, row-level inversion). Knits to the PDF. |
| `Response-Mathematical-Appendix.Rmd` / `.pdf` | Mathematical appendix: loss and gain scenarios (1a immediate contraction, 1b drift over time, 2a spatial contraction, 2b spatial contraction with drift; growth and expansion) for pi and allelic richness M. |
| `Response-functions.R` | Helper functions sourced by the Rmd files (meta-regression, plotting, null scenarios). |
| `model-mcmc*.R` | MCMCglmm prior and model-ensemble scripts; only sourced when a `RERUN` flag is TRUE. Write `tmp/metareg_model_results_*.csv`. |
| `analysis-ablation*.R`, `analysis-popgen-null.R` | Stand-alone scripts that write `tmp/ablation/` and `tmp/popgen_null/`, read by the supplement. |
| `nullgeneticloss/` | Matched-simulation project behind Text S8. `PLAN.md` (design), `CHECKPOINT.md` (state, decisions, exact run history), `R/01-13` (analysis and aggregation; `13_aggregate_micro_matched.R` is the aggregation behind Text S8, `08_aggregate_micro.R` is superseded), `scripts/*.py` (msprime simulators), `scripts/download_sim_data.sh` and `SHA256SUMS.txt` (large simulation tables), `tmp/` (results), `figs/`, `docs/` (superseded draft of Text S8, kept for provenance). |
| `sampling_simulation_coalescent-*.py` | msprime sampling-noise grids behind `pi_grid_simulation_results*.csv`. |
| `WFmoments_approximation_table_*.tsv` | Precomputed WFmoments solutions for habitat loss (edge contraction, fragmentation). |
| `dataLPI/` | Living Planet Database (2024 public release) and the species summary used in Text S6. |
| `Supporting Data 3 (systematic review dataset)- Final Dataset.csv` | Shaw et al. 2025 Supporting Data 3 (4,023 observations, 628 species). |
| `tmp/` | Cached intermediate objects read by the supplement (`*.rda`, `*.csv`). |
| `figs/` | Figure PDFs written by the supplement when `SAVEPLOTS=T`. |

## Reproduce

Requirements: R >= 4.5 with the packages in `install_packages.R`; pandoc >= 3.1; a LaTeX distribution with `xelatex`; Times New Roman (the setup chunk loads `/System/Library/Fonts/Supplemental/Times New Roman.ttf`, so it runs as-is on macOS only); Python 3.12 with `requirements.txt` for the simulations only.

```sh
git clone https://github.com/moiexpositoalonsolab/gendivmeta
cd gendivmeta
./reproduce.sh            # installs R packages, knits supplement and appendix
# or:  make               # PDFs only
```

Timing on a 10-core Mac (R 4.5.2): the supplement knit takes about 60 s and the appendix about 13 s, both from the cached objects in `tmp/`. The simulations (`./reproduce.sh --sims`, about 1 h on 4 cores for the stable replicates and several hours for the full sweeps) take many hours (the run logs project 0.4 h for the Ne=100 SMM sweep and 2-3 h for each matched Ne sweep on one core; see `nullgeneticloss/CHECKPOINT.md`). The commands in `reproduce.sh` for `--sims` are a template; the exact arguments of the reported runs are in CHECKPOINT.md.

The `_mevfix` scripts (`model-mcmc-mevfix.R`, `model-mcmc-alldataset-mevfix.R`, `analysis-ablation*-mevfix.R`, `rmd-inline-g-mevfix.R`) refit the Hedges' g models with Shaw's `HedgesG.err` (a sampling variance) as the measurement variance and write the `*_mevfix` caches in `tmp/` that the supplement reads; `nullgeneticloss/R/12b`, `13b`, `14b` give the matching per-locus-n versions of the simulation aggregation, MCMC null and iso-lines (`*_v3` outputs), and `15_mixture_scenarios.R` the mixture scenarios, all from the committed sweep summaries or the Zenodo tables.

Three scripts added after the first submission draft: `model-mcmc-logt.R` (meta-regressions with log2 generation interval and year-centred covariates; writes `tmp/metareg_model_results_logt_*.csv`, `tmp/logt_*.csv`, `figs/pct_vs_loggen.*`), `nullgeneticloss/R/04c_power_loci_based.R` (loci-based per-study detection floors, `tmp/*_v3_loci.csv`) and `nullgeneticloss/R/16_paired_He_AR.R` (paired within-study He/pi vs allelic-richness test, `tmp/paired_he_ar_*.csv`, `figs/paired_he_ar.*`); their outputs are committed and read by the supplement.

### Caches and flags

The supplement loads cached objects in `tmp/` for the slow steps. Flags inside the Rmd:

| Flag (chunk) | Default | Effect when TRUE |
|---|---|---|
| `rerun` (meta_hedge, meta_m_hedge) | FALSE | Refits the MCMCglmm models and overwrites `tmp/mcmc*.rda`. Seeded (`set.seed(20261024)`); the committed caches are the ones behind every number in the PDF. |
| `redo` (WFmoments, scenario 2b) | FALSE | Redraws the WFmoments scenario sample and overwrites `tmp/datsim_wfmoments_scenario2b.rda`. Seeded (`set.seed(20261024)`). |
| `RERUN` (model-ensemble chunks) | FALSE | Sources `model-mcmc*.R` (hours) and rewrites `tmp/metareg_model_results_*.csv`. |
| `RELOAD` (load simulations) | FALSE | Reads `pi_grid_simulation_results_realistic_loci.csv` (117 MB, Zenodo) and rebuilds `tmp/ms.rda`. |
| `REDO` (null_expectation_sampling, lpi) | FALSE | Redraws 1,000 subsampling replicates (`tmp/changesamples.rda`) / recomputes the LPI summary from `dataLPI/LPD_2024_public.csv`. |
| `SAVEPLOTS` | FALSE | Writes figure PDFs to `figs/`. |

## Large files

Raw simulation tables over 1 MB in `nullgeneticloss/tmp/` (SMM sweeps `micro_sweep_Ne*.csv`, matched sweeps `msprime_matched_Ne*.csv`, `msprime_results_*.csv`, `micro_stable_Ne*_reps60.csv`) and `pi_grid_simulation_results_realistic_loci.csv` are not in git. They are deposited on Zenodo (DOI to be added: https://doi.org/10.5281/zenodo.XXXXXXX) and fetched with `./reproduce.sh --download`. All aggregated summaries that feed the figures and tables of Text S8 (`micro_meta_summary_v2.csv`, `micro_meta_per_rep_v2.csv`, `mcmc_null_stable_v2.csv`, `smm_tail_*.csv`, `power_*_v2.csv`, `gen_summary.csv`, ...) are in git, so the supplement, including Text S8, knits without the raw tables. The raw tables are needed only to re-run `nullgeneticloss/R/06-13`. `./reproduce.sh --sims` regenerates them (about 1 h on 4 cores for the stable replicates; the full sweeps take several hours). SHA-256 checksums of the uncompressed files are in `nullgeneticloss/scripts/SHA256SUMS.txt`; `scripts/download_sim_data.sh` verifies them.

## Data provenance

- Systematic-review dataset: Shaw et al. 2025, Supporting Data 3. Zenodo https://doi.org/10.5281/zenodo.13903787 (CC BY 4.0). Redistributed here unchanged, with attribution.
- Living Planet Database 2024 public release, https://www.livingplanetindex.org/ (terms of use of the LPI apply).
- Simulation outputs: generated by the scripts here (msprime 1.4.2, stepwise-mutation model, SMM) with the seeds given in the scripts and in `nullgeneticloss/CHECKPOINT.md`.
- WFmoments tables: from the WFmoments model of Mualim et al., *PNAS* 2026, https://doi.org/10.1073/pnas.2514371123.

## License

Code: MIT (`LICENSE`). Text, figures and PDFs: CC BY 4.0. The Shaw et al. dataset keeps its own license (CC BY 4.0).

## Contact

Moises Exposito-Alonso, Department of Integrative Biology and HHMI, University of California Berkeley. moiexpositoalonso@berkeley.edu
