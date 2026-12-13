# gendivmeta

Code, data, supplement and simulations for:

Exposito-Alonso M. *Why does a global meta-analysis detect only a small loss of genetic diversity?* A re-analysis of Shaw et al., "Global meta-analysis shows action is needed to halt genetic diversity loss", *Nature* 638, 704–710 (2025), https://doi.org/10.1038/s41586-024-08458-x. Preprint of the first version: bioRxiv https://doi.org/10.1101/2025.08.01.663988.

Summary. Expressed as a change in diversity (log response ratio, back-transformed to percent), Shaw et al.'s data show a small average loss of expected heterozygosity and nucleotide diversity (about 1.1% on the log-response-ratio scale, 1.25% on the percentage scale) that is negative under every random-effects model, not detectable in observations spanning one generation or less, larger in long-interval observations (which are also the oldest), and not convertible into a magnitude of population decline because heterozygosity falls by only 1/(2Ne) per generation and individual observations cannot resolve changes below about 13%. Everything needed to reproduce the main text numbers, the main-text figures, the Supplementary Information (Texts S1–S9) and the Mathematical Appendix is in this repository; the raw simulation tables, which the knit does not need, are to be deposited on Zenodo ("Large files").

## Error convention (read this first)

Each observation's percentage change has a standard error computed from the reported across-locus standard deviations: SE_t = SD_t / √L_t, with L_t = Shaw et al.'s per-locus counts `ES.Early.N` / `ES.Recent.N` (fallback `N.Loci`), the same counts that reproduce their Hedges' g. Individuals are not the sampling unit of a mean over loci. Rows whose loci count is missing and whose `ES.*.N` equal the individual counts (three MHC amino-acid rows of *Ursus thibetanus*) have an undefined per-locus error: their SE is set to missing, so they drop out of error-weighted fits and stay in every unweighted statistic. `compute_diversity_change()` in `functions-gendivmeta.R` implements this; the first-submission version (SD/√individuals) is kept as `compute_diversity_change_individuals()` and the scripts that used it are in `archive/2025-individuals-SE/`. Shaw's `HedgesG.err` is a sampling variance and is passed to MCMCglmm as `mev` unchanged; Hedges' g is recalculated with the per-locus n and the variance g²/(2(n1 + n2 − 2)).

## What is where

| Path | Content |
|---|---|
| `Supplemental-Materials.Rmd` / `.pdf` | Supplementary Information, Texts S1–S9 (S1 metric subset and filters, S2 temporal shift and model ensembles, S3 within-species consistency, S4 population-genetic interpretation, S5 increases, S6 LPI abundance averages, S7 limitations, S8 design-matched simulation: stepwise-mutation model, detection floors, calibrated per-row tails, stable null, iso-lines and mixtures; S9 what the source studies of the 50 largest declines report). Knits to the PDF (about 70 s). |
| `Mathematical-Appendix.Rmd` / `.pdf` | Mathematical appendix: loss and gain scenarios (1a immediate contraction, 1b drift, 2a spatial contraction, 2b spatial contraction with drift; growth and expansion), sampling variance of He, π and allelic richness in individuals and loci, the matched-simulation calibration (about 4 s). |
| `functions-gendivmeta.R` | Helper functions sourced by both Rmd files (effect sizes, MCMCglmm wrappers, drift inversions, plotting). `functions-gendivmeta-locise.R` holds the same percentage-change functions and is sourced by the `_locise` producer scripts. |
| `create-dfci-locise.R`, `rmd-inline-pct_locise.R`, `rmd-inline-pct_locise_nloci.R` | Clean π/He and AR/A tables with the loci-based SE (`tmp/dfpici_locise.csv`, `tmp/dfmci_locise.csv`), the inline means (`tmp/rmd_inline_pct_locise*.csv`) and their sensitivity to which loci count enters the SE (`tmp/rmd_inline_pct_locise_nloci.csv`). |
| `model-mcmc-primary-final.R` | The quoted percentage-scale estimates: two chains of 250,000 iterations for the clean π/He and AR/A intercept models and the log-generation models (`tmp/primary_final*.csv`). |
| `analysis-b3-lnRR-strata-interval_locise.R` | The primary estimate since 2026-11-22: the log response ratio ln(π_present/π_past) ~ 1 with a PaperID random effect (two chains of 250,000; back-transformed 100(exp(b)−1)), its generation strata and log-interval models, and the geometric means (`tmp/b3_lnRR_strata_interval_locise.csv`). |
| `model-mcmc-pct_locise.R`, `model-mcmc-ratio_locise.R`, `model-mcmc-mevfix.R`, `model-mcmc-alldataset-mevfix.R` | Model ensembles on the percentage, log-ratio and Hedges' g scales (`tmp/metareg_model_results_*.csv`). |
| `analysis-ablation-pctchange_locise.R`, `analysis-ablation-*-mevfix.R`, `analysis-filter-sensitivity_locise.R`, `model-mcmc-logt_locise.R`, `analysis-b3-specification_locise*.R`, `analysis-e3-*.R`, `analysis-popgen-null.R` | Generation strata, filter variants, log-generation models, the lnRR + species model, heterogeneity (τ, prediction interval) and the kākāpō test (`tmp/ablation/`, `tmp/*.csv`). |
| `analysis-halves-audit.R` | The dataset split at the median interval of two generations: estimates of each half under five estimators and both placements of the ties, the contrast between halves, the era confound, composition and leave-one-paper-out (`tmp/halves_audit.csv`); its simulated stable null by half is `nullgeneticloss/R/28_lnrr_stable_null_by_stratum.R`. |
| `fig-fig3-candidate-decline-sources.R` | Fig. S40 (Text S9): the 50 units by reading and, per unit, the largest decline, the comparison with drift and what the source reports. Input `figs/fig3_candidate_decline_sources_classes.tsv` (one row per unit); output `figs/fig3_candidate_decline_sources.{pdf,png}`. The file names keep "fig3_candidate" from when it was drawn as a candidate main figure. |
| `figs/table_s30_significant_declines.tsv` | Table S30 (Text S9): one row per significant decline of the clean π/He set, matched to its observation by species and percentage change, with the population, the source paper and what it reports (checked against the papers by a second reader, 2026-12-12). The change, interval, implied effective size and sample size of the table are computed at knit time from `tmp/dfpici_locise.csv`; the knit stops if the groups disagree with the classes of main-text Fig. 2a (`figs/fig2_candidate_triage_classes.tsv`). |
| `figs/table_s31_decline_source_papers.tsv` | Table S31 (Text S9): the source papers of the 50 units of Fig. S40, one row per paper (`paper_id` is the `PaperID` of the dataset; two units draw on two papers), with the DOI or, for the one paper that has none, a link to the repository of its journal. Compiled from the `Citation` column of the dataset; each DOI was compared with its Crossref record (title, first author, year) and resolved at doi.org on 2026-12-13. The largest decline per paper is computed at knit time from `tmp/dfpici_locise.csv`, and the group headings are read from `fig-fig3-candidate-decline-sources.R`. |
| `fig-main-figures.R` | Main-text Fig. 1 (a–d) on the log-ratio axis (`figs/fig1_main.{pdf,png}`); the grey boxes of Fig. 1d are the sign-flip null of each stratum (R/29, R/30). Drawn from the cached tables (`tmp/dfpici_locise.csv`, `tmp/b3_lnRR_strata_interval_locise.csv`, `nullgeneticloss/tmp/realistic_null*.csv`). The script also draws an earlier two-panel Fig. 2 (`figs/fig2_main.{pdf,png}`), which is not the figure of the main text; its data, theme and panels are reused by the next script. Organism silhouettes from PhyloPic in `figs/silhouettes/` with licences and credits in `ATTRIBUTION.tsv`. |
| `fig-fig2-candidate-triage.R` | Main-text Fig. 2 (a–c); sources `fig-main-figures.R`. (a) Effective size implied by each decline, with the significant declines sorted by what their source papers report (classes and their basis in `figs/fig2_candidate_triage_classes.tsv`; the papers are in Table S30). (b) Effective size needed for a given loss. (c) The pooled estimate that the hierarchical model returns when every population declined by a known amount, on data simulated under each study's own design (`nullgeneticloss/tmp/lnrr_isoline_clean*.csv`, R/27). Output `figs/fig2_candidate_triage.{pdf,png}`. The file names keep "candidate" from when the figure was drawn as an alternative to `fig2_main`. |
| `analysis-inversion-fix.R`, `rmd-inline-g-mevfix.R` | Drift-inversion check (`tmp/inversion_fixed*.csv`) and g-scale inline values. |
| `nullgeneticloss/` | Matched-simulation project behind Text S8: `PLAN.md`, `CHECKPOINT.md` (design, state, run history), `R/`, `scripts/`, `tmp/` (results read by the supplement), `figs/`. Each script starts with a header that says what it does; run the R scripts from `nullgeneticloss/`. |
| `nullgeneticloss/scripts/` | msprime simulators: `sim_msprime_micro.py` (one microsatellite per locus under the stepwise-mutation model, one realisation per row of the dataset; the simulation of Text S8), `sim_msprime_matched.py` (the same per-row design with sequence loci), `sim_msprime.py` (first version, by demographic scenario), `sim_smm_allele_count_variance.py` (variance of the number of alleles, stepwise against infinite alleles; for `R/04b`), `sim_variance_n_L.py` (sampling variance of He, π and allelic richness by individuals and loci; for `R/18`). `download_sim_data.sh` + `SHA256SUMS.txt` fetch and check the large tables. |
| `nullgeneticloss/R/` | `01`–`03` structure of the dataset, analytical expectations and their figure; `04`, `04b`, `04c`, `23` detection floors (`04c` and `23` are the loci-based ones that the supplement reports); `05` meta-analysis of synthetic data with the structure of the dataset; `06`–`08`, `13`, `13b` aggregation of the simulated sweeps into meta-analytic estimates (`08` is superseded by `13`); `09` simulated against observed change per row; `10`, `10b`, `10c` per-row inversion and noise floor; `11`, `22` per-row null tails and their calibration; `12`, `12b`, `12c` stable null of the model intercept (`12c` with the loci-based SE); `14*` iso-lines and `15*` mixtures (`_locise` versions are the reported ones); `16*` paired He–AR; `17` allele time dependence; `18` sampling variance; `19`–`21` numerical checks of the claims on the simulation, the theory and the metric comparisons; `24`–`26` era and stable-replicate checks; `27`, `28` the nulls, iso-lines and mixtures refitted on the log response ratio; `29`, `30` nulls that carry the dispersion of the data (sign flip by paper), overall and by stratum. `./reproduce.sh --sims` runs the simulators and then the first chain (`01`, `02`, `04`, `04b`, `05`–`07`, `09`–`14`); the commands for the reported `_locise` and log-ratio versions are in the cache table below. `make_micro_dist_fig.R` and `make_n4_fig.R` (in `nullgeneticloss/`) draw two diagnostic figures that the supplement does not include. |
| `sampling_simulation_coalescent-*.py`, `WFmoments_approximation_table_*.tsv` | msprime sampling-noise grids and precomputed WFmoments solutions for habitat loss. |
| `dataLPI/` | Living Planet Database (2024 public release) and the species summary of Text S6. |
| `Supporting Data 3 (systematic review dataset)- Final Dataset.csv` | Shaw et al. 2025 Supporting Data 3 (4,023 observations, 628 species), unchanged. |
| `tmp/`, `figs/` | Cached objects read by the supplement; figure exports (written when `SAVEPLOTS = TRUE`). |
| `analysis-b4-tests.R`, `analysis-filter-sensitivity.R`, `fig-e3-fig2b-candidate.R` | Checks that the knit does not read: per-study tests and direction counts (`tmp/b4_tests.csv`), the first version of the filter sensitivity (`tmp/filter_sensitivity.csv`; the reported one is `analysis-filter-sensitivity_locise.R`), and the points of a candidate panel on the effective size needed for a given loss (`tmp/e3_fig2b_points.csv`). |
| `archive/` | Superseded and audit-only scripts, kept for provenance (see `archive/README.md`). |

## Reproduce

Requirements: R >= 4.5 with the packages in `install_packages.R` (knitr is pinned to 1.51: knitr 1.52 breaks the table captions and cross-references of the supplement); pandoc >= 3.1; a LaTeX distribution with `xelatex`; Times New Roman (the setup chunk loads `/System/Library/Fonts/Supplemental/Times New Roman.ttf` when present and falls back to the default serif font otherwise); Python 3.12 with `requirements.txt` for the simulations only. The figure scripts draw in Helvetica (set the environment variable `FIGFONT` to use another installed typeface).

```sh
git clone https://github.com/moiexpositoalonsolab/gendivmeta
cd gendivmeta
./reproduce.sh            # installs R packages, knits the supplement and the appendix (about 75 s)
# or:  make               # both PDFs; make supplement / make appendix
make figures              # main-text Fig. 1 and Fig. 2, and Fig. S40, into figs/
```

Timing on a 10-core Mac (R 4.5.2): supplement about 70 s, appendix about 4 s, both from the cached objects in `tmp/` and `nullgeneticloss/tmp/`. The knit never refits: every `rerun`/`RERUN`/`REDO`/`RELOAD` flag is FALSE and the cached objects are the ones behind every number in the PDFs. The simulations (`./reproduce.sh --sims`) take hours; the exact arguments of the reported runs are in `nullgeneticloss/CHECKPOINT.md`.

### Regenerating the caches

| Cache | Producer | Runtime |
|---|---|---|
| `tmp/dfpici_locise.csv`, `tmp/dfmci_locise.csv`, `tmp/rmd_inline_pct_locise*.csv` | `Rscript create-dfci-locise.R`; `Rscript rmd-inline-pct_locise.R` | 1 min |
| `tmp/primary_final*.csv` | `Rscript model-mcmc-primary-final.R` | 2 min |
| `tmp/b3_lnRR_strata_interval_locise.csv` | `Rscript analysis-b3-lnRR-strata-interval_locise.R` | 5 min |
| `tmp/metareg_model_results{,_m,_deltaSE}_locise.csv` | `Rscript model-mcmc-pct_locise.R <pi|m> <SE column> <k> <K>` for each chunk, then `Rscript model-mcmc-pct_locise.R combine` | hours (32 models × 2 outcomes) |
| `tmp/metareg_model_results_logratio{,_m}_locise.csv` | `Rscript model-mcmc-ratio_locise.R` | 30 min |
| `tmp/metareg_model_results*_mevfix.csv`, `tmp/*_mevfix.rda` | `Rscript model-mcmc-mevfix.R`; `Rscript model-mcmc-alldataset-mevfix.R`; `Rscript analysis-ablation-*-mevfix.R` | hours |
| `tmp/ablation/pctchange_by_*_locise.csv` | `Rscript analysis-ablation-pctchange_locise.R` | 15 min |
| `tmp/metareg_model_results_logt_pct_*_locise.csv` | `Rscript model-mcmc-logt_locise.R` | 20 min |
| `tmp/filter_sensitivity_locise.csv`, `tmp/b3_lnRR_species_locise*.csv`, `tmp/e3_heterogeneity.csv`, `tmp/e3_kakapo.csv` | `Rscript analysis-filter-sensitivity_locise.R`; `Rscript analysis-b3-specification_locise.R`; `Rscript analysis-e3-heterogeneity.R`; `Rscript analysis-e3-kakapo.R` | 5–15 min each |
| `tmp/inversion_fixed*.csv` | `Rscript analysis-inversion-fix.R` | 1 min |
| `nullgeneticloss/tmp/calibrated_tails*.csv`, `e4_*.csv`, `e5_*.csv` | `Rscript nullgeneticloss/R/22_calibrated_tails.R`, `24_era_tails_e4.R`, `25_stable_bonferroni_e4.R`, `26_era_contrast_e5.R` (run from `nullgeneticloss/`) | seconds to 1 min |
| `nullgeneticloss/tmp/mcmc_null_stable_locise*.csv` | `Rscript nullgeneticloss/R/12c_mcmc_null_stable_locise.R` | 10 min, 3 cores |
| `nullgeneticloss/tmp/mcmc_isoline_clean_v2*_locise.csv`, `mixture_scenarios_v2*_locise.csv` | `14_mcmc_isoline_clean_locise.R` + `14_isoline_summary_locise.R`; `15_mixture_scenarios_locise.R` | hours |
| `nullgeneticloss/tmp/lnrr_null_stable*.csv`, `lnrr_isoline_clean*.csv`, `lnrr_mixture*.csv` | `NCORE=8 Rscript R/27_lnrr_stable_isoline_mixture.R` (from `nullgeneticloss/`): the stable null, iso-line and 90%-collapse mixtures (rules A, B) refitted with the log response ratio as the response | 15 min, 8 cores |
| `nullgeneticloss/tmp/lnrr_null_stable_by_stratum*.csv` | `NCORE=8 Rscript R/28_lnrr_stable_null_by_stratum.R`: the sampling-only stable null refitted to the rows at ≤1, ≤2 and >2 generations | 10 min, 8 cores |
| `nullgeneticloss/tmp/realistic_null.csv` | `NCORE=8 Rscript R/29_realistic_null.R`: nulls for the pooled change that carry the dispersion of the data (sign flip by paper; simulation × k; simulation + noise calibrated at ≤1 generation), for all rows and the two halves at the median interval. The simulated stable datasets contain sampling noise only and give a range about half as wide | 17 min, 8 cores |
| `nullgeneticloss/tmp/realistic_null_strata.csv`, `realistic_null_share.csv`, `realistic_null_calibration.csv`, `realistic_null_asymmetry.csv` | `NCORE=8 Rscript R/30_signflip_null_by_stratum.R`: the sign-flip null by the strata of Fig. 1d and for the share of declines; observed against simulated spread at ≤1 generation on the same rows; Egger-type slope and estimates by precision third | 3 min, 8 cores |
| `nullgeneticloss/tmp/paired_he_ar_*_locise.csv` | `16_paired_He_AR_locise.R` | 5 min |
| `nullgeneticloss/tmp/per_row_power_v3_loci.csv`, `figs/detection_floor_v3_loci.pdf` | `04c_power_loci_based.R`; `23_detection_floor_fig_locise.R` | minutes |

All stochastic steps use `set.seed(20261024)` (ensembles: 20261024 + model index). The scripts resolve the repository root with `here::here()`; run them from the root.

## Large files

Raw simulation tables over 1 MB in `nullgeneticloss/tmp/` (`micro_sweep_Ne*.csv`, `msprime_matched_Ne*.csv`, `msprime_results_*.csv`, `micro_stable_Ne*_reps60.csv`) and `pi_grid_simulation_results_realistic_loci.csv` are not in git. They are to be deposited on Zenodo; until the deposit exists the record id in `nullgeneticloss/scripts/download_sim_data.sh` is a placeholder and `./reproduce.sh --download` cannot fetch them. All aggregated summaries that feed Text S8 are in git, so the supplement knits without the raw tables. SHA-256 checksums of the uncompressed files are in `nullgeneticloss/scripts/SHA256SUMS.txt`.

## Data provenance

- Systematic-review dataset: Shaw et al. 2025, Supporting Data 3, Zenodo https://doi.org/10.5281/zenodo.13903787, licence CC BY 4.0. Redistributed here unchanged, with attribution.
- Living Planet Database 2024 public release, https://www.livingplanetindex.org/ (the LPI terms of use apply).
- Simulation outputs: generated by the scripts here (msprime 1.4.2, stepwise-mutation model) with the seeds in the scripts and `nullgeneticloss/CHECKPOINT.md`.
- WFmoments tables: from the model of Mualim et al., *PNAS* 2026, https://doi.org/10.1073/pnas.2514371123.

## License

Code: MIT (`LICENSE`). Text, figures and PDFs: CC BY 4.0. The Shaw et al. dataset keeps its own licence (CC BY 4.0). The organism silhouettes in `figs/silhouettes/` come from PhyloPic and keep their own licences (public domain, CC BY 3.0 and, for two of them, CC BY-SA 3.0), listed with their credits in `figs/silhouettes/ATTRIBUTION.tsv`.

## Contact

Moises Exposito-Alonso, Department of Integrative Biology and HHMI, University of California, Berkeley. moisesexpositoalonso@gmail.com
