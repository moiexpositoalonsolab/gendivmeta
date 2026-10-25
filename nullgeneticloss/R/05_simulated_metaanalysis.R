## 05_simulated_metaanalysis.R
## Phase 6 of PLAN.md: simulated meta-analysis on Shaw-structured synthetic data.
##
## For each scenario × replicate, generate observed (M_early, M_recent) per row
## given (a) a true % change determined by the scenario and (b) sampling noise
## drawn from the row's actual Early.Error / Recent.Error and N.
## Then compute Shaw-style aggregate effect sizes (Hedges' g, % change) and
## compare the recovered distribution to Shaw's published values.
##
## Decline expectation uses the GDAR power law (Mualim 2026):
##   true_pct_loss = 1 - (1 - A_loss)^z
## where z ~ scenario distribution. We deliberately AVOID using Ne for short-term
## decline (Mualim 2026 shows short-term loss is largely Ne-independent for
## modest A_loss). Drift-only null scenarios SWEEP Ne across orders of magnitude.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(tidyr)
})

set.seed(20260501)

PROJ <- here::here()   # repo root (run from inside the gendivmeta repo)
NGL  <- file.path(PROJ, "nullgeneticloss")
DATA <- file.path(PROJ, "Supporting Data 3 (systematic review dataset)- Final Dataset.csv")

d <- read.csv(DATA, check.names = TRUE, stringsAsFactors = FALSE)
for (col in c("Early.Sample.N", "Recent.Sample.N", "N.Loci", "N.bp",
              "Early.Diversity", "Recent.Diversity",
              "Early.Error", "Recent.Error",
              "Early.Ne", "Recent.Ne")) {
  if (col %in% names(d)) d[[col]] <- suppressWarnings(as.numeric(d[[col]]))
}

## Use the "clean" subset that matches the Rmd: π/He + AR/A, nuclear, 2-timepoint, non-domesticated.
## For now, use π/He (Group2) + AR/A (Group1), no further filters.
keep <- d$Diversity.Type.Group %in% c("Group1", "Group2") &
        !is.na(d$Early.Diversity) & d$Early.Diversity > 0 &
        !is.na(d$Recent.Diversity) & d$Recent.Diversity > 0 &
        !is.na(d$Early.Sample.N) & d$Early.Sample.N >= 2 &
        !is.na(d$Recent.Sample.N) & d$Recent.Sample.N >= 2
d2 <- d[keep, ]
cat(sprintf("Working subset: %d rows (Group1 + Group2)\n", nrow(d2)))

## Generation interval (default 1 if missing/zero)
d2$t_gen <- d2$Gen.interval
d2$t_gen[is.na(d2$t_gen) | d2$t_gen <= 0] <- 1

## SDs: use observed Early.Error / Recent.Error if present and positive,
## otherwise impute median per metric group.
imp <- d2 %>%
  group_by(Diversity.Type.Group) %>%
  summarise(med_e = median(Early.Error[Early.Error > 0], na.rm = TRUE),
            med_r = median(Recent.Error[Recent.Error > 0], na.rm = TRUE),
            .groups = "drop")
d2 <- d2 %>%
  left_join(imp, by = "Diversity.Type.Group") %>%
  mutate(SD_early  = ifelse(is.na(Early.Error)  | Early.Error  <= 0, med_e, Early.Error),
         SD_recent = ifelse(is.na(Recent.Error) | Recent.Error <= 0, med_r, Recent.Error))

## Helper: compute Hedges' g and pct per row given (M1, M2, SD1, SD2, N1, N2)
compute_es <- function(M1, M2, SD1, SD2, N1, N2) {
  pooled_sd <- sqrt(((N1 - 1) * SD1^2 + (N2 - 1) * SD2^2) / (N1 + N2 - 2))
  pooled_sd <- pmax(pooled_sd, 1e-9)
  d_es      <- (M2 - M1) / pooled_sd
  J         <- 1 - 3 / (4 * (N1 + N2) - 9)
  g_es      <- J * d_es
  var_g     <- (N1 + N2) / (N1 * N2) + g_es^2 / (2 * (N1 + N2 - 2))
  pct       <- 100 * (M2 - M1) / M1
  list(g = g_es, var_g = var_g, pct = pct)
}

## Scenario generators: return the TRUE proportional change for each row.
## Output is a vector of true_delta (e.g. -0.05 means -5% change) per row.
scenario_true_delta <- function(scen, n_rows, t_gen, Ne = NA) {
  switch(scen,
    "NULL_NOISE_NO_DRIFT" = rep(0, n_rows),
    "DRIFT_Ne_100"        = -(1 - (1 - 1/(2 * 100))^t_gen),
    "DRIFT_Ne_1000"       = -(1 - (1 - 1/(2 * 1000))^t_gen),
    "DRIFT_Ne_10000"      = -(1 - (1 - 1/(2 * 10000))^t_gen),
    "DRIFT_Ne_100000"     = -(1 - (1 - 1/(2 * 100000))^t_gen),
    "DRIFT_Ne_1000000"    = -(1 - (1 - 1/(2 * 1000000))^t_gen),
    "DECLINE_z003_A50"    = {
      z <- 0.03; A <- 0.50
      rep(-(1 - (1 - A)^z), n_rows)
    },
    "DECLINE_z030_A50"    = {
      z <- 0.30; A <- 0.50
      rep(-(1 - (1 - A)^z), n_rows)
    },
    "DECLINE_HET"         = {
      ## per row: A ~ Beta calibrated to mean 0.5, z ~ U(0, 0.45)
      A <- pmin(pmax(rbeta(n_rows, 4, 4), 0.01), 0.95)
      z <- runif(n_rows, 0.0, 0.45)
      -(1 - (1 - A)^z)
    },
    stop("unknown scenario: ", scen)
  )
}

## Single replicate: takes a scenario, returns aggregate stats
run_replicate <- function(scen, d2) {
  n <- nrow(d2)
  true_delta <- scenario_true_delta(scen, n, d2$t_gen)

  ## True means
  M1_true <- d2$Early.Diversity
  M2_true <- M1_true * (1 + true_delta)

  ## Observed means: noise SD = study SD / sqrt(N)
  SE1 <- d2$SD_early  / sqrt(pmax(d2$Early.Sample.N, 1))
  SE2 <- d2$SD_recent / sqrt(pmax(d2$Recent.Sample.N, 1))
  M1_obs <- M1_true + rnorm(n, 0, SE1)
  M2_obs <- M2_true + rnorm(n, 0, SE2)

  es <- compute_es(M1_obs, M2_obs, d2$SD_early, d2$SD_recent,
                   d2$Early.Sample.N, d2$Recent.Sample.N)

  ## Aggregate
  ok    <- is.finite(es$g) & is.finite(es$var_g) & es$var_g > 0 &
           is.finite(es$pct) & abs(es$pct) < 1000
  g     <- es$g[ok]
  vg    <- es$var_g[ok]
  pct   <- es$pct[ok]
  w     <- 1 / vg

  data.frame(
    scenario        = scen,
    n_used          = sum(ok),
    g_arith         = mean(g),
    g_weighted      = sum(w * g) / sum(w),
    pct_arith       = mean(pct),
    pct_weighted    = sum(w * pct) / sum(w),
    pct_trim        = mean(pct[abs(pct) < 200]),
    pct_median      = median(pct)
  )
}

## ---- Run all scenarios ----
scenarios <- c("NULL_NOISE_NO_DRIFT",
               "DRIFT_Ne_100", "DRIFT_Ne_1000", "DRIFT_Ne_10000",
               "DRIFT_Ne_100000", "DRIFT_Ne_1000000",
               "DECLINE_z003_A50", "DECLINE_z030_A50", "DECLINE_HET")
N_REPS <- 200

results <- do.call(rbind, lapply(scenarios, function(scen) {
  cat(sprintf("Running %s ... ", scen))
  t0 <- Sys.time()
  reps <- do.call(rbind, lapply(seq_len(N_REPS), function(i) {
    res <- run_replicate(scen, d2)
    res$rep <- i
    res
  }))
  cat(sprintf("%.1fs\n", as.numeric(Sys.time() - t0, units = "secs")))
  reps
}))

## ---- Summarise ----
summ <- results %>%
  group_by(scenario) %>%
  summarise(
    n_reps         = n(),
    g_arith_mean   = mean(g_arith),
    g_arith_sd     = sd(g_arith),
    g_arith_p025   = quantile(g_arith, 0.025),
    g_arith_p975   = quantile(g_arith, 0.975),
    g_w_mean       = mean(g_weighted),
    g_w_sd         = sd(g_weighted),
    g_w_p025       = quantile(g_weighted, 0.025),
    g_w_p975       = quantile(g_weighted, 0.975),
    pct_arith_mean = mean(pct_arith),
    pct_arith_p025 = quantile(pct_arith, 0.025),
    pct_arith_p975 = quantile(pct_arith, 0.975),
    pct_trim_mean  = mean(pct_trim),
    pct_trim_p025  = quantile(pct_trim, 0.025),
    pct_trim_p975  = quantile(pct_trim, 0.975),
    .groups = "drop"
  )

cat("\n--- Recovered effect-size distributions (Group1 + Group2) ---\n")
print(summ, digits = 3)

write.csv(results, file.path(NGL, "tmp/sim_meta_results_per_rep.csv"), row.names = FALSE)
write.csv(summ,    file.path(NGL, "tmp/sim_meta_summary.csv"),         row.names = FALSE)

## ---- Locate Shaw's observed values in each null distribution ----
## Shaw observed (from the response paper):
##   Full data Hedges g  ≈ -0.117
##   Clean π/He+AR/A     g ≈ -0.084
##   Clean π/He pct      ≈ -1.40 (MCMCglmm)
SHAW_G_FULL  <- -0.117
SHAW_G_CLEAN <- -0.084
SHAW_PCT     <- -1.40

placement <- summ %>%
  rowwise() %>%
  mutate(
    p_below_g_clean = mean(results$g_weighted[results$scenario == scenario] <= SHAW_G_CLEAN),
    p_below_pct     = mean(results$pct_trim[results$scenario == scenario]   <= SHAW_PCT)
  ) %>%
  ungroup() %>%
  select(scenario, g_w_mean, g_w_p025, g_w_p975, p_below_g_clean,
         pct_trim_mean, pct_trim_p025, pct_trim_p975, p_below_pct)
cat("\n--- Where does Shaw's observed value sit in each null/scenario? ---\n")
print(placement, digits = 3)
write.csv(placement, file.path(NGL, "tmp/sim_meta_placement.csv"), row.names = FALSE)

## ---- Figures ----
theme_paper <- function() {
  theme_minimal(base_family = "serif") +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.ticks       = element_line(color = "grey"),
          axis.ticks.length = unit(0.1, "cm"),
          legend.position  = "bottom")
}

scen_levels <- c("NULL_NOISE_NO_DRIFT",
                 "DRIFT_Ne_100", "DRIFT_Ne_1000", "DRIFT_Ne_10000",
                 "DRIFT_Ne_100000", "DRIFT_Ne_1000000",
                 "DECLINE_z003_A50", "DECLINE_z030_A50", "DECLINE_HET")
scen_labels <- c("Null: no drift, no decline",
                 "Drift only, Ne=10²", "Drift only, Ne=10³", "Drift only, Ne=10⁴",
                 "Drift only, Ne=10⁵", "Drift only, Ne=10⁶",
                 "Decline: GDAR z=0.03, A=50%",
                 "Decline: GDAR z=0.30, A=50%",
                 "Decline: heterogeneous (z, A drawn)")
results$scenario <- factor(results$scenario, levels = scen_levels, labels = scen_labels)

p_g <- ggplot(results, aes(x = g_weighted)) +
  geom_histogram(bins = 30, fill = "grey60", color = "white", linewidth = 0.2) +
  geom_vline(xintercept = SHAW_G_CLEAN, color = "red", linewidth = 0.7) +
  geom_vline(xintercept = SHAW_G_FULL,  color = "darkred",
             linewidth = 0.7, linetype = "dashed") +
  facet_wrap(~ scenario, scales = "free_y", ncol = 3) +
  labs(x = "Recovered weighted mean Hedges' g (200 replicates)",
       y = "Number of replicates",
       title = "Where does Shaw's observed Hedges' g sit?",
       subtitle = sprintf("Solid red: clean subset g = %.3f. Dashed: full data g = %.3f",
                          SHAW_G_CLEAN, SHAW_G_FULL)) +
  theme_paper()
ggsave(file.path(NGL, "figs/sim_meta_g_distribution.pdf"), p_g, width = 10, height = 7)
ggsave(file.path(NGL, "figs/sim_meta_g_distribution.png"), p_g, width = 10, height = 7, dpi = 200)

p_pct <- ggplot(results, aes(x = pct_trim)) +
  geom_histogram(bins = 30, fill = "grey60", color = "white", linewidth = 0.2) +
  geom_vline(xintercept = SHAW_PCT, color = "red", linewidth = 0.7) +
  geom_vline(xintercept = 0,        color = "navy",
             linewidth = 0.5, linetype = "dotted") +
  facet_wrap(~ scenario, scales = "free_y", ncol = 3) +
  labs(x = "Recovered arithmetic mean % change (trimmed |pct|<200)",
       y = "Number of replicates",
       title = "Where does Shaw's observed % change sit?",
       subtitle = sprintf("Red: Shaw clean π/He = %g%%. Navy dotted: zero.",
                          SHAW_PCT)) +
  theme_paper()
ggsave(file.path(NGL, "figs/sim_meta_pct_distribution.pdf"), p_pct, width = 10, height = 7)
ggsave(file.path(NGL, "figs/sim_meta_pct_distribution.png"), p_pct, width = 10, height = 7, dpi = 200)

cat("\nDone.\n")
