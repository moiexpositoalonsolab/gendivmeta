# nullgeneticloss — Checkpoint (2026-05-01; updated 2026-10-24)

## 2026-10-25 — PI follow-up phase: loci-based floors, paired He-vs-AR test, log-generation models (via Claude Code)

- **Loci-based detection floors (`R/04c_power_loci_based.R`).** SE of a study's mean diversity = ES.*.SD / sqrt(L) (unpaired, across-locus SD; n = ES.*.N, N.Loci for 81% of rows). Median floors: He/pi 37.5% (IQR 19-64, N = 1,611), Ho 43.2%, AR/A 49.4%; share able to detect a 6% loss 6.6% / 2.1% / 3.4% (He/pi "about 7%", not "fewer than 5%"). Outputs `tmp/power_by_metric_v3_loci.csv`, `power_by_metric_marker_v3_loci.csv`, `per_row_power_v3_loci.csv`, and the `q1_*.csv` diagnostics (Tajima variance of pi vs n; grid and SMM SD elasticities). Reason: the grid and SMM nulls are paired designs (both samples from one genealogy), so between-locus coalescent variance cancels there; for the unpaired comparison Shaw analyses, loci, not individuals, set the noise. The paired SMM floor (11.8%) stays as a sampling-only lower bound; the +-6.7% half-width is sampling-only.
- **Paired He-vs-AR test (`R/16_paired_He_AR.R`, seed 20261024).** Pairs of He/pi and AR/A rows from the same PaperID, species, location and sampling years (836 pairs; 691 clean; 668 strict). Raw allele counts (A) track sampling effort (rho 0.54 with log sample-size ratio), rarefied AR does not. On the 385 clean AR-only pairs, MCMCglmm %: He/pi -0.85 [-1.78, +0.20], AR -2.40 [-4.54, -0.40] (pMCMC 0.018); g: He -0.032 ns, AR -0.130 [-0.214, -0.051]. The excess is largest beyond 10 generations (AR -6.6%). AR also moves at <= 2 generations (-2.8%), so part is non-demographic. The earlier AR/A-vs-He contrast was weak evidence because A and AR were pooled. Outputs `tmp/paired_he_ar_*.csv`, `figs/paired_he_ar.*`.
- **Log-generation models (`model-mcmc-logt.R`, root).** Shaw-style MCMCglmm with log2(generation interval) centred at the median, and linear counterparts refitted with identical settings (nitt 60,000, burn-in 6,000, thin 20; 71 fits; outputs `tmp/metareg_model_results_logt_*.csv`, `tmp/logt_*.csv`, `figs/pct_vs_loggen.*`). Clean pi/He: change at the median 2-generation interval -1.42% [-2.43, -0.43], slope -0.44% per doubling [-0.87, -0.01]; log t beats linear t in DIC for pi/He % (by 9.8) and for g (by 12.8), but once the year midpoint is in the model neither time slope is significant and a positive year effect remains.
- **`R/17_allele_time_dependence.R` (P6 fix round):** Wright-Fisher infinite-alleles forward simulation of the time dependence of expected allele and heterozygosity loss after a contraction (N0 = 10,000 to 100/1,000/10,000, 50 generations); outputs `tmp/allele_time_dependence{,_fit}.csv`, `figs/allele_time_dependence.*`; supersedes the earlier analytical log t argument for allelic richness.
- **The -4.2% is explained by year standardisation.** Shaw's Z.Year and Z.Gen are z-scores over the FULL dataset (mean year 1968), whereas the clean pi/He rows span 1988-2010, so the Z = 0 intercept (-4.22% [-6.13, -2.18]) is evaluated about 30 years outside the subset. With the year centred within the subset the intercept is -0.7 to -0.8% (ns) under either time scale. It is not a generation-interval effect.

## 2026-10-24 (final) — Shaw's HedgesG.err is a variance; per-locus n; v3 re-aggregation; `_mevfix` refits; mixture scenarios (via Claude Code)

- **HedgesG.err is Shaw's sampling VARIANCE of g** (SE = sqrt(HedgesG.err)); MCMCglmm `mev` must receive it unsquared. The earlier code squared an SE-type quantity or used Early.Error-type columns.
- **Per-locus n reproduces Shaw's g.** With n1 = ES.Early.N, n2 = ES.Recent.N (fallback N.Loci) and the ES.*.SD columns, 97.4% of the 3,908 rows with ES SDs match Shaw's HedgesG within 0.01 (individual-based n: 59%); variance ratio median 1.000 (`tmp/micro_reproduction_check_v3.csv`).
- **v3 re-aggregation:** `R/13b_aggregate_micro_matched_perlocus.R` (g with per-locus n; same-row anchors, iso-lines also on log(N0/N1), distinguishability), `R/12b_mcmc_null_stable_perlocus.R` (MCMCglmm stable null, g only), `R/14b_mcmc_isoline_clean_perlocus.R` (g iso-lines, clean rows). Outputs `tmp/*_v3*.csv`, `figs/micro_g_vs_change_v3.*`. The % outputs (v2) are unchanged and remain valid. v2 g outputs are superseded by v3.
- **`_mevfix` refits (supplement):** `model-mcmc-mevfix.R`, `model-mcmc-alldataset-mevfix.R`, `analysis-ablation-mevfix.R`, `analysis-ablation-generations-mevfix.R`, `rmd-inline-g-mevfix.R` refit only the Hedges' g models with mev = HedgesG.err; outputs `tmp/*_mevfix.rda|csv`, `tmp/ablation/*_mevfix.*`. Per-fit partial results are cached in `tmp/mevfix_parts/` (git-ignored).
- **Mixture scenarios:** `R/15_mixture_scenarios.R` re-uses the sweep (no new simulation) to map a fraction f of collapsed rows (random, longest-interval, Red-List) onto the recovered estimators (`tmp/mixture_scenarios_v2*.csv`, `figs/mixture_scenarios_v2.*`).
- **Tails re-run:** `tmp/smm_tail_species.csv` and `smm_tail_summary.csv` updated (previous versions kept locally as `*.pre-A1.csv`, git-ignored); `figs/null_scenario_SMM*` regenerated.

## 2026-10-24 — Text S8 finalisation: v2 aggregation, per-row null tails, Ewens power, noise-floor sensitivity (via Claude Code; manuscript-finalization graph, decisions in `submission-2026-10/decisions/DECISIONS.md`)

Binding decisions for what is cited from this folder: v2 pipeline only; all v1 g-scale outputs are retired.

- **v2 SD fix (F4).** `R/13_aggregate_micro_matched.R` (renamed from `11_aggregate_micro_matched.R` to avoid a clash with `11_smm_perrow_null_tails.R`) computes per-row Hedges' g with Shaw's effect-size SDs (`ES.Early.SD`, `ES.Recent.SD`), which reproduce Shaw's own HedgesG column. `08_aggregate_micro.R` used `Early.Error`/`Recent.Error` as the SD; that column is an SE, CI or variance for 720 of 2,301 rows, so its g was on a different scale. Observed reference values are now computed on exactly the simulated rows with the same estimators (same-row anchors), not from the MCMCglmm intercept of a different subset. Outputs: `tmp/*_v2.csv`, `figs/micro_{g,pct}_vs_change_v2.*`. `R/12_mcmc_null_stable.R` gives the Shaw-style MCMCglmm null on stable replicates (`tmp/mcmc_null_stable_v2.csv`).
- **Stable-population null (F2).** `R/11_smm_perrow_null_tails.R` builds a per-row SMM sampling null for He rows (stable cells, 15 reps/row/Ne in the sweeps plus `micro_stable_Ne*_reps60.csv`, 60 reps/row/Ne) and recounts the observed %-change tails in both directions (`tmp/smm_tail_*.csv`, `smm_perrow_null_quantiles.csv`). Percent-scale tail numbers are valid. The pooled-g block of this script (`smm_pooled_stable_null.csv`) used the same wrong SD as 08 and is not cited (header comment added; code unchanged).
- **Count-metric power (F3).** `R/04_power_analysis.R` clamped D to 0.999 for AR/A and Ne, so SE collapsed to about 0 and the AR/A "99.2% detect 6%" and Ne "100%" rows were artifacts. `R/04b_power_count_metrics.R` uses Ewens sampling variance for AR/A (`tmp/*_v2.csv`, `scripts/sim_smm_allele_count_variance.py`). Result: AR/A is not better powered than He/pi (floor 42.6% vs 37.6%); the earlier claim is retired. Header of `04_power_analysis.R` now points to 04b.
- **Row-level inversion and noise floor (F9).** `R/10b_row_level_inversion_sensitivity.R` and `R/10c_noise_floor_stats.R` vary the technical-noise floor added to each row's simulated SD. The posteriors stay near the prior at every floor; only 1-10% of rows are informative, nearly all with large observed changes. Decision (option C): one short bullet in Text S7 (inverse-model limitations); no figure, no pooled-marginal result, no hierarchical-model promise, and no Red List claim. The earlier Red-List-flatness remark in the 2026-09-22 entry is withdrawn. Noise-floor wording: most of the spread in observed %-change is already present in records spanning <= 1 generation (IQR 10.6% vs 13.9% overall) and widens only for records spanning > 10 generations.
- **MCMC iso-line (I5).** `R/14_mcmc_isoline_clean.R` fits the Shaw-style MCMCglmm (Table S5 m2_pweak) to the clean pi/He rows of the sweep cells (4 Ne x 6 changes x 15 reps) and interpolates the decline that reproduces -1.40% (`tmp/mcmc_isoline_clean_v2*.csv`). Text S8 only, always with 'assuming a uniform decline of every population'.
- **Superseded.** `R/08_aggregate_micro.R` (v1 g; `micro_meta_summary.csv`, `micro_g_vs_change.*` not cited) and the draft `resultsNew.Rmd/.pdf` (g-scale numbers wrong; copy kept in `docs/resultsNew_superseded.Rmd`, replaced by Text S8 in `Response-GlobalMetaAnalysisGenetics.Rmd`). v1 numbers must not be quoted: -0.006 [-0.04, +0.03], 35/65/85/93%, "blind to 0-50%".
- **Repository housekeeping (I4).** Absolute paths in R/01-06 and the msprime scripts replaced by `here::here()` / `Path(__file__)`. Factor-4 docstring typo in `scripts/sim_msprime_micro.py` fixed (comment only; calibration is empirical). Large raw tables (> 50 MB sweeps, `msprime_results_*`, `micro_stable_*_reps60`, `row_posterior_grid.csv`) are git-ignored; `scripts/download_sim_data.sh` and `scripts/SHA256SUMS.txt` fetch and verify them from Zenodo (record id to be added).
- **Phase 8: done.**

## 2026-09-22 — Row-level Bayesian inversion (first pass; via Claude Code)

Follow-up to open question #3 (per-row Ne/decline heterogeneity, never
implemented). Motivated by PI's observation that the 08 sweep assumes every
row shares one (Ne, change_c) — unrealistic given 628 species of very
different status. New script `R/10_row_level_inversion.R` reuses the existing
`tmp/micro_sweep_Ne*.csv` grid with **no new simulation**: for each row, its
own 15 replicate draws at each of the 28 (Ne_anc x change_c) cells become an
empirical likelihood for that row's own observed % change (obs_pct vs
mean_sim/sd_sim, technical-noise floor 8.66% added in quadrature, estimated
from the Gen.interval<=1 stratum's IQR). Flat prior over the grid. Outputs:
`tmp/row_posterior_{grid,summary}.csv`, `tmp/pooled_*.csv`,
`tmp/decline_by_redlist.csv`, `figs/pooled_posterior_heatmap.*`,
`figs/pooled_marginal_{change,Ne}.*`, `figs/row_informativeness_hist.*`,
`figs/decline_by_redlist.*`.

**Results:**
- Per-row informativeness: median posterior entropy 0.98 (1.0 = flat/prior),
  89% of rows have entropy > 0.9. Independently reproduces the Phase 4 power
  analysis (median detection floor 37.6%) via a completely different method —
  good cross-validation.
- Equal-weight pooled marginal over decline is nearly flat (mass 0.12-0.15
  across all 7 grid values, uniform = 0.143) and over Ne is exactly flat
  (0.246-0.257, uniform = 0.25). **This is expected, not a null result to
  over-read**: averaging independent per-row posteriors estimates the
  population distribution of *private* per-species (Ne_i, c_i) values, which
  is a different quantity from 08's shared-parameter inversion (one Ne/c for
  the whole dataset, likelihoods multiplied not posteriors averaged) — the
  latter is far more informative *if* the shared-parameter assumption holds,
  which is exactly the assumption being relaxed here. A flat pooled marginal
  under full independence is the correct behavior when per-row power is this
  low; it does not contradict 08's 65-93% iso-line result, it answers a
  different question.
- Red List stratification (mean per-row P(true decline >=50%), n=1,413 rows
  with a status): LC 0.559, NT 0.577, VU 0.525, EN 0.563, CR 0.582 — flat,
  no monotonic signal with threat status. Clean, usable result independent of
  the pooling-method caveat above: whatever this model recovers per row is
  unrelated to actual IUCN status.
- Ne validation against directly-reported Ne: only 3 rows overlap (the ~160
  rows with reported Ne are mostly Group1/count-metric rows, outside the
  Group2/Group3 SMM sweep) — not usable, too small to test.

**Interpretation:** the useful, load-bearing results here are the entropy
cross-validation and the Red-List-flatness check — both defensible as-is.
The pooled marginal is NOT yet the "distribution of Ne and decline across
species" the PI asked for; that requires the real next step: a genuinely
hierarchical partial-pooling model (row-level (Ne_i, c_i) drawn from shared
hyper-distributions, fit by Gibbs/MCMC so rows borrow strength through the
hyperparameters instead of being averaged independently). This first pass
demonstrates why that structure is necessary — naive independent-row
inversion + flat pooling can't sharpen past the prior given per-row power
this low, by construction.

**Open follow-ups:**
- Build the hierarchical version (shared Ne_i ~ lognormal(mu,sigma), c_i ~
  mixture prior; Gibbs/MCMC) — the actual ask, not yet done.
- Sensitivity-check the 8.66% technical-noise floor (currently one
  IQR/1.349 estimate from Gen.interval<=1 rows).
- Grid is still coarse (4 Ne x 7 change); revisit once/if the hierarchical
  version shows the marginal needs finer resolution.

## 2026-08-19 — Full microsatellite (SMM) sweep; paper switched to SMM model

The July SMM upgrade (`scripts/sim_msprime_micro.py`: stepwise-mutation
microsatellite loci, empirically calibrated mu, single noisy realization per row)
had only been run for the stable cell (Ne=2000, c=0; `tmp/micro_stable_all.csv`).
Today the FULL grid was run: Ne_anc ∈ {500, 2000, 10000} × change_c ∈
{+0.5, 0, −0.25, −0.5, −0.75, −0.9, −0.99} × 15 reps × 2,301 eligible rows
(~725k realizations, ~27 min on 3 parallel processes, 0 errors).
Outputs: `tmp/micro_sweep_Ne{500,2000,10000}.csv`.

- `R/08_aggregate_micro.R` (new) → `tmp/micro_meta_summary.csv`,
  `figs/micro_{g,pct}_vs_change.{pdf,png}`. **Flat-then-cliff replicates under
  SMM**; iso-lines for observed g=−0.084 essentially unchanged: ~65% decline at
  Ne=500, ~85% at 2000, ~93% at 10000.
- `R/09_micro_sim_vs_obs.R` (new) → `tmp/micro_sim_vs_obs_correlation.csv`.
  Per-row r ≈ 0 in every cell. Per-row spread: SMM SD 10–13 vs 23 observed —
  the SMM model closes the old 10× dispersion gap to ~2×; remainder attributed
  to study-level technical variance, sampling-design differences, Ne
  heterogeneity, extraction/rounding error. Empirical noise floor: rows with
  Gen.interval ≤ 1 already show IQR 10.6% (vs 13.9% overall).
- `../resultsNew.Rmd` updated so ALL simulation-based tables/figures (N2 tables,
  Figures N1–N2, N4 correlation table) use the SMM model; N4 rewritten around
  the ~2× spread + noise-floor argument; re-knitted to `resultsNew.pdf`.
- Fixed dead absolute paths (pre-`masterprojects/` move) in
  `scripts/sim_msprime_micro.py` and `R/07_aggregate_matched.R`.

Addendum (same day): added ancestral **Ne=100** to the sweep
(`tmp/micro_sweep_Ne100.csv`) and switched the figures to a blue gradient
(deeper blue = smaller Ne; `NE_COLS` in 08). At Ne=100 moderate declines start
to register (−25% → g=−0.049; −50% → −0.136) and the observed g=−0.084 maps to
only ~35% decline — iso-lines now 35/65/85/93% for Ne=100/500/2000/10000, which
strengthens the non-identifiability argument but qualifies the blindness claim
(now stated for Ne≥500). resultsNew.Rmd findings (1)–(3), Summary, and tables
updated; re-knitted.

Next: per-row Ne distribution (step C); study-level technical-error term
calibrated on the ≤1-generation stratum (step D); SMM-based count-metric
(AR/A) sims; consider same SMM treatment for the coalescent-grid sims used in
Response-GlobalMetaAnalysisGenetics.Rmd.

## What's done

### Phase 1 — Data structure (`R/01_shaw_structure.R`)
- N=4,023 obs / 628 species / 882 papers.
- **Median Gen.interval = 2.4; 48.5% ≤ 2 gen; 78% ≤ 10 gen; skewness = 31.5.**
- Markers: 75% microsatellite, 5% allozyme, 5% nucleotide, 3% SNPs.
- Median Early.Sample.N = 37, N.Loci = 10, N.bp = 519. Small.
- Only 4% of rows report Ne; median = 5,948 when reported.
- Outputs: `tmp/gen_summary.csv`, `tmp/metric_tab.csv`, `tmp/marker_tab.csv`, `figs/gen_interval_hist.pdf`.

### Phase 2 — Analytical null per row (`R/02_analytical_null.R`)
For each of 4,023 rows, computed expected Δπ% under three scenarios:
- **S1 stable Ne (drift only)**: mean across data = **−0.4%**, median = **−0.02%** (essentially zero).
- **S2 realistic decline (50% area, mean Fst=0.27)**: mean = **−6.7%**.
- **S3 heterogeneous decline**: mean = **−6.8%**.

Calibrated to Mualim 2026 PNAS short-term predictions (4.7% π loss at 50% area, Fst=0; 9% at Fst=0.9).

Outputs: `tmp/expected_per_row.csv`, `tmp/expected_aggregate.csv`, `tmp/expected_by_gen.csv`.

### Phase 3 — Headline figure (`R/03_observed_vs_expected_fig.R`)
Observed vs. expected mean % change across generation-interval bins (π/He + AR/A combined):

| Gen bin | N | Observed | Stable-Ne | Realistic decline |
|---|---|---|---|---|
| ≤1     | 813 | +0.87% | −0.004% | **−6.12%** |
| 1–2    | 528 | −0.90% | −0.014% | **−6.14%** |
| 2–5    | 473 | −0.83% | −0.029% | **−6.16%** |
| 5–10   | 296 | −0.81% | −0.062% | **−6.85%** |
| 10+    | 572 | −4.09% | −0.27%  | **−6.62%** |

**Bottom line: Shaw's observations are within striking distance of the stable-Ne null, far from the realistic-decline expectation.** The observed pattern (more negative at longer Gen.interval) is the signature of drift in finite Ne — exactly what's expected for *any* finite population, declining or stable.

Outputs: `figs/observed_vs_expected.pdf`, `figs/scatter_obs_vs_expected.pdf`, `tmp/headline_summary.csv`.

### Phase 4 — Power analysis (`R/04_power_analysis.R`)
For each row, computed minimum % change detectable at 80% power, using actual N1, N2, and N.Loci.

**For π/He (the metric carrying Shaw's signal):**
- Median detection floor: **37.6%**.
- p25–p75: 22%–77%.
- **Only 1.7% of π/He observations can individually detect a 6% real decline.**

For Ho (Group3): median floor 31.3%, 1.4% can detect 6%.

For AR/Ne (count-valued metrics): formula does not apply correctly (treated as bounded fraction). **TODO**: redo with appropriate variance model for count metrics — but qualitatively, Ne especially has small SE relative to magnitude, so AR/A/Ne are higher-power per row than π/He.

Outputs: `figs/detection_floor.pdf`, `tmp/power_by_marker.csv`, `tmp/power_by_metric.csv`.

## Three sentences this material supports for the Warning paper

1. *Shaw et al.'s data structure (median 2.4-generation temporal span, median 37 samples × 10 microsatellite loci) sits in the design region where realistic genetic-diversity declines predicted by population genetic theory (Mualim et al. 2026) are essentially undetectable.*
2. *Across generation-interval strata, the observed mean % change in within-population diversity is 0–4%, statistically consistent with a stable-Ne null and far from the −6 to −7% predicted under realistic 50% area-loss scenarios.*
3. *To meet the GBF target of detecting deviations from 90% genetic-diversity preservation requires monitoring designs an order of magnitude larger in samples × loci than the typical microsatellite study currently in the global meta-analysis literature.*

## Phase 6 — msprime coalescent simulations (RUNNING)

### Implementation
- `scripts/sim_msprime.py` — per-row coalescent sim with msprime 1.3.4.
- For each Shaw row: simulate constant or post-decline Ne with samples at two times
  (Gen.interval ago and present); compute He via `ts.diversity()` averaged across
  N.Loci independent loci; output mean and SD per sample-time.
- BinaryMutationModel with mutation rate calibrated to each row's
  Early.Diversity (`mu = (He / (1-He)) / (4 Ne)` for Group2; π-style for Group1).
- `R/06_aggregate_msprime.R` — converts simulated relative change into
  synthetic Recent.Diversity on the data scale, computes Hedges' g per row using
  data SDs and Ns, aggregates via inverse-variance weighting + arithmetic mean.

### Completed (8/9 finished, 1 at 84%)
9 scenarios, 500 rows × 30 reps each, ~13–15 min per scenario.
Stable: Ne ∈ {100, 1000, 10000}. Decline: A ∈ {1%, 5%, 10%, 20%, 50%, 75%}, T_decline = 5 gen ago, Ne_ancestral = 5000.

### Recovered effect sizes (msprime, 500-row subsample × 30 reps)

| Scenario | g_w mean | g_w 95% CI | pct_trim mean | p(g ≤ Shaw clean −0.084) |
|---|---|---|---|---|
| stable_Ne_100   | +0.022 | [−0.130, +0.130] | +0.470% | **6.7%** |
| stable_Ne_1000  | +0.014 | [−0.048, +0.080] | +0.260% | 0% |
| stable_Ne_10000 | −0.001 | [−0.065, +0.066] | +0.235% | 0% |
| decline 1%      | −0.002 | [−0.060, +0.081] | +0.263% | 0% |
| decline 5%      | +0.007 | [−0.058, +0.087] | +0.250% | 0% |
| decline 10%     | −0.015 | [−0.085, +0.047] | +0.231% | 3.3% |
| decline 20%     | +0.005 | [−0.073, +0.080] | +0.218% | 0% |
| decline 50%     | −0.006 | [−0.076, +0.058] | +0.135% | 3.3% |
| decline 75%     | +0.007 | [−0.061, +0.078] | +0.177% | 0% |

### Apples-to-apples observed value (same 500-row subset)
- **Shaw observed trimmed mean % change in this subset: −0.83%**
- Full Shaw Group1+Group2 trimmed mean: +0.01%

### Interpretation

**The decline-percentage gradient is FLAT across 1%–75% area loss.** All decline scenarios yield mean Hedges' g near zero (±0.01) and pct_trim around +0.2%. This is the central result: **within-population diversity is insensitive to the magnitude of recent habitat loss when the surviving population continues to be panmictic** — exactly the point your group made in Mualim 2026 (within-deme π_local barely responds while species-wide π_species drops following MAR).

**Shaw's observed g = −0.084 sits at the edge of the stable_Ne_100 distribution** (6.7% probability of recovering ≤ that value by chance). It is outside the 95% CI of all other scenarios. This is consistent with the dataset being dominated by populations with effective sizes Ne ~ a few hundred where pure drift, integrated across many studies and generations, produces apparent shifts of this magnitude.

**Critically, NO decline scenario from 1% to 75% area loss recovers Shaw's observed −0.084 with non-trivial probability.** This rules out the interpretation that Shaw's reported global decline is a measurement of within-population diversity response to habitat loss — that response is undetectable in the data, regardless of how severe the loss is.

### Caveats
- Simulation has a small positive bias in pct_trim from the (R−E)/E ratio asymmetry when M values are noisy. Affects absolute mean by ~+0.3 to +0.5%, not relative comparisons. **Fix in next iteration: use log-ratio.**
- BinaryMutationModel underestimates microsat allelic richness — but for the relative-change pipeline it's adequate.
- Decline scenarios assume Ne reduction *5 generations ago*. For studies with Gen.interval > 5, the early sample predates the decline, which weakens the predicted signal further. For studies with Gen.interval < 5, the early sample post-dates it — also weakened. Need to vary T_decline for full cleanness.
- Per-row Ne in decline scenarios is fixed at 5000 → 5000(1−A). Should sweep Ne_ancestral too.

### Limitations to revisit
- Per-site diversity from BinaryMutationModel doesn't match microsat scale
  natively (microsats are multi-allelic). Workaround: use *relative change*
  from sim and apply to data's Early.Diversity.
- Mutation calibration assumes population at equilibrium — fine for stable
  scenarios; for decline scenarios, the *ancestral* He is what gets calibrated
  to data's Early.Diversity.
- AR/A (Group1) currently treated under same model — separate stepwise mutation
  model is the proper future fix.

### Outputs (when sims finish)
- `tmp/msprime_results_<scenario>.csv` — per-row × per-rep simulated M values.
- `tmp/msprime_meta_per_rep.csv` — per-rep aggregate effect sizes.
- `tmp/msprime_meta_summary.csv` — per-scenario summary across reps.
- `tmp/msprime_meta_placement.csv` — Shaw observed value's location in each null.
- `figs/msprime_g_distribution.pdf` — headline figure for Warning paper.
- `figs/msprime_pct_distribution.pdf` — companion.

## Still to build

### Phase 5 — Within-pop vs across-pop decoupling (NEXT)
- Use Mualim 2026 WFmoments-style toy simulation: stable Ne, 50% area loss, Fst=0.27.
- Track π_local (within deme) vs π_species (across demes) over time.
- Show: π_local barely moves short-term; π_species drops with MAR-like dynamics.
- Headline: Shaw measures π_local; the policy claim is about π_species.
- ETA: 1 day. Will use simple analytic two-deme island model first; SLiM later if needed.

### Phase 6 — Meta-analytic recovery on simulated data (NEEDED)
- Generate synthetic Shaw datasets under each scenario (×100 reps).
- Run Shaw-style MCMCglmm (or fast inverse-variance pool).
- Compute distribution of meta-analytic g and % change under null and decline.
- Show: observed g lies in null distribution, not decline distribution.
- ETA: 2–3 days; this is the big one.

### Phase 7 — Power: monitoring design floor (NEEDED)
- For target detection of 5%, 10%, 15% loss at 80% power: how many samples × loci × populations × generations needed?
- Build the GBF compliance figure.
- ETA: 2 days.

### Phase 8 — Refine power model for count metrics (DONE 2026-10-24: `R/04b_power_count_metrics.R`, Ewens variance; see the 2026-10-24 entry)
- Proper variance models for AR (Ewens sampling), A (multinomial), Ne (estimator-dependent).
- Replace placeholder formula in `04_power_analysis.R`.

## Theoretical anchors (Mualim 2026 inputs hardcoded)
| Quantity | Value | Source |
|---|---|---|
| Mean Fst (LPI species pool) | 0.27 (SD 0.21) | Mualim 2026 Table S19 |
| z_GDAR mean | 0.03 | Mualim 2026, mean across 29 species |
| z_GDAR range | 0.0–0.45 | Mualim 2026 |
| z_MAR mean | 0.30 (IQR ±0.15) | Exposito-Alonso 2022 Table 1 |
| Short-term π loss at 50% area, Fst=0 | 4.7% | Mualim 2026 Fig. 1 |
| Short-term π loss at 50% area, Fst=0.9 | 9% | Mualim 2026 Fig. 1 |
| Mid-term π loss at 50% area | ~50% (Ne/2 gen) | Mualim 2026 Fig. 1B |
| Avg mid-term π loss IUCN species | 9.5% [3.4–13.1] | Mualim 2026 |

## Open questions / decisions needed from PI

1. **Branch strategy** — currently sitting in `master` of `gendivmeta` as `nullgeneticloss/`. Spin out as own repo when this becomes a paper, or keep here?
2. **WFmoments dependency** — the headline analyses use analytical approximations calibrated to Mualim 2026's published numbers. To do Phases 5–7 rigorously with full WFmoments, need to install the package from Zenodo (Mualim 2026 ref. 55). Worth doing now or stay analytic for the Warning?
3. **Ne assignment** — for the 96% of rows missing Ne, used global median (5,948). Alternatives: (a) species-specific Ne from a database, (b) marker-derived Ne (more work), (c) simulate a distribution of Ne values per row to propagate uncertainty. Recommend (c) for the final paper.
4. **Within-pop vs across-pop** — confirm framing: Shaw measures π_local; we argue MAR/GDAR claims are π_species. This needs to be in the Warning intro/methods, not just figure caption.
