# nullgeneticloss — matched-simulation null for global genetic diversity loss meta-analyses

## Purpose

Build a quantitative null model for what genetic-diversity-change meta-analyses (Shaw et al. 2025) *can plausibly detect* given:

1. The actual data structure of the meta-analysis (generation intervals, sample sizes, markers, metrics).
2. Realistic decline scenarios anchored to **Mualim et al. 2026 PNAS** (WFmoments, GDAR) and **Exposito-Alonso et al. 2022 Science** (MAR).
3. The within-population vs. across-population metric distinction (Shaw measures within-pop; MAR/GDAR are species-wide).

The output is a feed for the *Scientist's Warning to Humanity on Genetic Diversity Loss* — specifically the "Quantitative Foundation" section showing observed-vs-expected loss, the detection floor, and what monitoring designs are required to meet GBF targets.

## Three core questions

**Q1.** Given the realistic distribution of Δπ, ΔAR a species *should* show under Mualim 2026 expectations, applied to the actual generation intervals / sample sizes / markers / metrics in Shaw, what meta-analytic effect size (Hedges' g, % change) would we *expect* to recover?

**Q2.** What fraction of the Shaw-style meta-analysis dataset has enough power to detect any decline at all? Stratified by generation interval, marker type, sample size, and metric.

**Q3.** Conditional on the design, how much sequencing × how many populations × how long a temporal window are required to achieve 80% power to detect Mualim 2026's predicted losses (5–15% π over Ne/2 generations)?

## Conceptual scaffolding

- **Within-pop π / He** under habitat loss is **insensitive on short timescales** (Mualim 2026 Fig. 1B,C; Fig. 2E).
  - Short-term π loss for unstructured pop with 50% area loss: ~4.7% (Fst≈0).
  - Short-term π loss for structured pop with 50% area loss: ~9% (Fst≈0.9).
  - Half-life of approach to new equilibrium ≈ Ne/2 generations.
- **Across-pop π_species / allelic richness M** drops faster (MAR power law: 1 − (1−A_loss)^z, z ≈ 0.3).
- **Shaw's metrics are mostly within-pop**: He, Ho, π. → expected short-term signal ≈ 0.
- **Shaw's data is short-window**: median Gen.interval = 2.4, half ≤ 2 generations.
- **Conclusion**: Shaw's design should detect ≈ 0 even under realistic decline. The reported g = -0.11 is therefore not a measure of decline but of: (a) drift in the long-gen tail, (b) metric pooling artifacts, (c) species-specific bottlenecks unrelated to global trend, (d) noise.

## Roadmap

### Phase 1 — Characterize Shaw's data structure (ETA: 1 day)
- `R/01_shaw_structure.R` — distributions of Gen.interval, sample sizes, markers, metrics, Ne.
- Output: `tmp/shaw_structure.csv`, `figs/shaw_structure.pdf`.

### Phase 2 — Analytical null per observation (ETA: 2 days)
- `R/02_analytical_null.R` — for each Shaw row, compute expected Δπ, ΔAR using:
  - Drift-only baseline (no decline): Δπ = -(1 - (1-1/(2Ne))^t).
  - Mutation-drift balance: stable populations have E[Δπ] = 0.
  - Realistic Mualim 2026 decline scenario per species (sample area loss from IUCN distribution; Fst from species-pool empirical distribution mean=0.27 SD=0.21).
  - GDAR short-term π loss: 1 − (1−A_loss)^z_GDAR, z drawn from Mualim 2026 distribution (mean 0.03, IQR 0–0.45).
  - WFmoments mid-term using approximation table from Mualim 2026 SI.
- Output: `tmp/expected_per_row.csv`.

### Phase 3 — Forward-simulate Shaw's analysis on the null (ETA: 3 days)
- `R/03_simulate_metaanalysis.R` — generate synthetic datasets matching Shaw's structure under several scenarios:
  - **NULL_STABLE**: no decline; only sampling + drift noise.
  - **NULL_DECLINE_MEAN**: realistic mean decline scenario (50% area loss, mean Fst).
  - **NULL_DECLINE_HET**: heterogeneous decline (each species draws scenario from IUCN / LPI distribution).
- For each scenario, replicate ×100, fit Shaw-style MCMCglmm (or shortcut: arithmetic g + inverse-variance weighted z).
- Output: `tmp/sim_metaanalysis_results.csv`, `figs/observed_vs_expected.pdf`.

### Phase 4 — Power analysis (ETA: 2 days)
- `R/04_power.R` — for each cell of (Gen.interval × N.Loci × N.samples × metric), compute power to detect a given effect size.
- Heatmap: which cells of the design space are well-powered?
- Show where Shaw observations sit; show how few are in the well-powered zone.
- Output: `tmp/power_grid.csv`, `figs/power_landscape.pdf`.

### Phase 5 — Within vs across population decoupling figure (ETA: 1 day)
- `R/05_within_vs_across.R` — using WFmoments / SLiM, show that under realistic decline:
  - Across-population π_species drops following MAR.
  - Within-population π_local is nearly flat in short term.
  - Shaw measures π_local; the policy claim is about π_species.
- Output: `figs/within_vs_across.pdf`.

### Phase 6 — Sequencing requirements (ETA: 2 days)
- `R/06_monitoring_requirements.R` — given GBF target (90% diversity preservation), Mualim 2026 expected loss rates, and detection power: how many genomes × how many populations × how long must monitoring run?
- Output: `tmp/monitoring_requirements.csv`, `figs/monitoring_design_floor.pdf`.

## Dependencies

- R packages: `MCMCglmm`, `dplyr`, `ggplot2`, `data.table`, `mar` (Mualim 2026), eventually `WFmoments` (Spence/Mualim) and SLiM v4.
- Data: `../Supporting Data 3 (systematic review dataset)- Final Dataset.csv`.
- Theory inputs from Mualim 2026 SI: Fst empirical distribution (mean 0.27, SD 0.21), z_GDAR distribution (mean 0.03, range 0–0.45), WFmoments approximation tables.

## Output products for the Warning paper

- **Figure W1**: observed-vs-expected meta-analytic effect size under three scenarios (stable, mean decline, heterogeneous decline) with Shaw point overlaid. Headline: Shaw's observed g is *consistent with stable-Ne null*, not with realistic decline.
- **Figure W2**: power landscape showing detection floor; Shaw's data overlay. Headline: most data is in the undetectable zone.
- **Figure W3**: within-pop vs across-pop divergence. Headline: Shaw measures the wrong quantity.
- **Figure W4**: monitoring design requirements for GBF compliance. Headline: action item.

## Repository conventions

- Scripts numbered `R/0X_*.R`; each writes its outputs to `tmp/` and figures to `figs/`.
- Each script is self-contained and re-runnable from project root (`Rscript R/0X_...R`).
- Long-running sims write a `*.done` flag; downstream scripts check before re-running.
- Random seeds set at top of each sim script.

## Branch / repo strategy

This folder lives inside `gendivmeta/` for now. If it grows into a standalone paper, spin out as its own repo. Until then, all commits to `master` of `gendivmeta`.
