#!/usr/bin/env Rscript
# analysis-ablation-generations-mevfix.R (A5, 2026-10-24): corrected copy of
# analysis-ablation-generations.R. Shaw's HedgesG.err is the sampling VARIANCE of g
# (DECISIONS.md G1): HedgesG.se = sqrt(HedgesG.err); mev = HedgesG.err (not squared);
# metaztest(HedgesG, HedgesG.se). set.seed(20261024) before every MCMCglmm fit.
# nitt/burnin/thin unchanged. Split loops parallelised (mclapply). Outputs suffixed _mevfix.
#
# Ablation by generation interval: where does the signal come from?
# Split data at multiple thresholds and test each stratum.
#

library(dplyr)
library(tidyr)
library(MCMCglmm)
library(coda)
library(ggplot2)
library(cowplot)

# setwd(here::here())  # run from REPO
source("functions-gendivmeta.R")
library(parallel)
NCORES <- as.integer(Sys.getenv("MEVFIX_CORES", "3"))
MCMCglmm <- function(...) { set.seed(20261024); MCMCglmm::MCMCglmm(...) }
dir.create("tmp/ablation", showWarnings = FALSE, recursive = TRUE)

cat("=== Loading data ===\n")
d <- read.csv("Supporting Data 3 (systematic review dataset)- Final Dataset.csv") %>%
  dplyr::mutate(Common.Name = ifelse(Common.Name == "maize", "Maize", Common.Name))

d$Early.Sample.N <- as.numeric(d$Early.Sample.N)
d$Recent.Sample.N <- as.numeric(d$Recent.Sample.N)
d$Gen.interval <- as.numeric(d$Gen.interval)
d$Interval <- as.numeric(d$Interval)
d$N.Loci <- as.numeric(d$N.Loci)
d$observation <- 1:nrow(d)
d$HedgesG.se <- sqrt(d$HedgesG.err)
d$M.Gen.interval <- d$Gen.interval - median(d$Gen.interval, na.rm = TRUE)
d$M.Year.Midpoint <- d$Year.Midpoint - median(d$Year.Midpoint, na.rm = TRUE)

shaw_prior <- list(
  R = list(V = 1, nu = 0.002),
  G = list(G1 = list(V = 1, nu = 0.002))
)

# ============================================================================
# Helper function to run all three methods on a subset
# ============================================================================
run_analysis <- function(df_sub, label) {
  df_valid <- df_sub[!is.na(df_sub$HedgesG) & !is.na(df_sub$HedgesG.err) &
                       is.finite(df_sub$HedgesG) & is.finite(df_sub$HedgesG.err) &
                       df_sub$HedgesG.err > 0, ]
  n_obs <- nrow(df_valid)
  if (n_obs < 10) return(NULL)

  arith_mean <- mean(df_valid$HedgesG, na.rm = TRUE)
  arith_se <- sd(df_valid$HedgesG, na.rm = TRUE) / sqrt(n_obs)
  mz <- metaztest(df_valid$HedgesG, df_valid$HedgesG.se)

  df_valid$var <- df_valid$HedgesG.err  # variance as is
  df_mcmc <- df_valid[!is.na(df_valid$PaperID), ]

  mcmc_mean <- mcmc_lower <- mcmc_upper <- mcmc_pMCMC <- NA
  tryCatch({
    mod <- MCMCglmm(HedgesG ~ 1, random = ~PaperID, data = df_mcmc,
                    mev = df_mcmc$var, verbose = FALSE, prior = shaw_prior,
                    nitt = 110000, burnin = 10000, thin = 100)
    s <- summary(mod)$solutions
    mcmc_mean <- s[1, "post.mean"]
    mcmc_lower <- s[1, "l-95% CI"]
    mcmc_upper <- s[1, "u-95% CI"]
    mcmc_pMCMC <- s[1, "pMCMC"]
  }, error = function(e) cat(sprintf("  MCMCglmm failed: %s\n", e$message)))

  data.frame(
    label = label, N = n_obs,
    N_species = length(unique(df_valid$Binomen.rotl)),
    N_papers = length(unique(df_valid$PaperID)),
    gen_median = median(df_valid$Gen.interval, na.rm = TRUE),
    gen_mean = mean(df_valid$Gen.interval, na.rm = TRUE),
    arith_mean = arith_mean, arith_se = arith_se,
    arith_sig = abs(arith_mean) > 1.96 * arith_se,
    wt_mean = mz$Weighted_mean, wt_p = mz$p, wt_sig = mz$p < 0.05,
    mcmc_mean = mcmc_mean, mcmc_lower = mcmc_lower, mcmc_upper = mcmc_upper,
    mcmc_pMCMC = mcmc_pMCMC,
    mcmc_sig = if (!is.na(mcmc_lower) && !is.na(mcmc_upper)) mcmc_lower > 0 | mcmc_upper < 0 else NA,
    prop_negative = mean(df_valid$HedgesG < 0, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}


# ============================================================================
# PART 1: Binary splits at different thresholds
# ============================================================================
cat("\n=== PART 1: Binary splits by generation interval ===\n\n")

d_gen <- d[!is.na(d$Gen.interval), ]
quantiles <- quantile(d_gen$Gen.interval, probs = c(0.25, 0.5, 0.75, 0.90, 0.95), na.rm = TRUE)
cat("Generation interval quantiles:\n")
print(quantiles)

thresholds <- c(1, 2, 5, 10, 20, 50, 100)
jobs <- expand.grid(thr = thresholds, stratum = c("low", "high"), stringsAsFactors = FALSE)
jobs <- jobs[order(jobs$thr, jobs$stratum != "low"), ]
binary_results <- bind_rows(mclapply(seq_len(nrow(jobs)), function(j) {
  thr <- jobs$thr[j]; st <- jobs$stratum[j]
  sub <- if (st == "low") d_gen %>% filter(Gen.interval <= thr) else d_gen %>% filter(Gen.interval > thr)
  r <- run_analysis(sub, sprintf(if (st == "low") "≤%d gen" else ">%d gen", thr))
  if (!is.null(r)) { r$threshold <- thr; r$stratum <- st }
  cat(sprintf("  done %s %d gen\n", st, thr))
  r
}, mc.cores = NCORES, mc.preschedule = FALSE))

cat("\n\n=== Binary split results ===\n")
binary_results %>%
  select(label, N, gen_median, arith_mean, mcmc_mean, mcmc_pMCMC, mcmc_sig, prop_negative) %>%
  mutate(across(where(is.numeric), ~round(., 4))) %>%
  print(row.names = FALSE)

write.csv(binary_results, "tmp/ablation/generation_binary_splits_mevfix.csv", row.names = FALSE)


# ============================================================================
# PART 2: Quartile splits
# ============================================================================
cat("\n\n=== PART 2: Quartile splits ===\n\n")

d_gen$gen_quartile <- cut(d_gen$Gen.interval,
                          breaks = c(-Inf, quantile(d_gen$Gen.interval, c(0.25, 0.5, 0.75), na.rm = TRUE), Inf),
                          labels = c("Q1 (lowest)", "Q2", "Q3", "Q4 (highest)"),
                          include.lowest = TRUE)

quartile_results <- bind_rows(mclapply(levels(d_gen$gen_quartile), function(q) {
  df_q <- d_gen %>% filter(gen_quartile == q)
  cat(sprintf("  %s: N=%d, gen range=[%.1f, %.1f]\n", q, nrow(df_q),
              min(df_q$Gen.interval), max(df_q$Gen.interval)))
  r <- run_analysis(df_q, q)
  if (!is.null(r)) r$quartile <- q
  r
}, mc.cores = NCORES, mc.preschedule = FALSE))

cat("\n=== Quartile results ===\n")
quartile_results %>%
  select(label, N, gen_median, gen_mean, arith_mean, mcmc_mean, mcmc_pMCMC, mcmc_sig, prop_negative) %>%
  mutate(across(where(is.numeric), ~round(., 4))) %>%
  print(row.names = FALSE)

write.csv(quartile_results, "tmp/ablation/generation_quartile_splits_mevfix.csv", row.names = FALSE)


# ============================================================================
# PART 3: Same but on the CLEAN subset (pi/He + AR/A, nuclear, 2-timepoint, no domestics)
# ============================================================================
cat("\n\n=== PART 3: Generation splits on CLEAN data subset ===\n\n")

d_clean <- d_gen %>%
  filter(Statistical.Method == 2) %>%
  filter(is.na(Domestic.Pest.Pathogen.Status)) %>%
  filter(Genome == "Nuclear") %>%
  filter(is.na(Extreme.Value)) %>%
  filter(Diversity.Type %in% c("pi", "He", "AR", "A"))

cat(sprintf("Clean subset: N=%d\n", nrow(d_clean)))

clean_binary <- bind_rows(mclapply(seq_len(nrow(jobs)), function(j) {
  thr <- jobs$thr[j]; st <- jobs$stratum[j]
  sub <- if (st == "low") d_clean %>% filter(Gen.interval <= thr) else d_clean %>% filter(Gen.interval > thr)
  r <- run_analysis(sub, sprintf(if (st == "low") "clean ≤%d gen" else "clean >%d gen", thr))
  if (!is.null(r)) { r$threshold <- thr; r$stratum <- st }
  r
}, mc.cores = NCORES, mc.preschedule = FALSE))

cat("\n=== Clean subset binary split results ===\n")
clean_binary %>%
  select(label, N, gen_median, arith_mean, mcmc_mean, mcmc_pMCMC, mcmc_sig, prop_negative) %>%
  mutate(across(where(is.numeric), ~round(., 4))) %>%
  print(row.names = FALSE)

write.csv(clean_binary, "tmp/ablation/generation_binary_clean_mevfix.csv", row.names = FALSE)


# ============================================================================
# PART 4: Per-metric × generation interaction
# ============================================================================
cat("\n\n=== PART 4: Metric × generation interaction ===\n\n")

# Use median split for simplicity
gen_med <- median(d_gen$Gen.interval, na.rm = TRUE)
cat(sprintf("Splitting at median = %.1f generations\n\n", gen_med))

big_metrics <- c("He", "pi", "AR", "A", "Ho", "Ne", "h", "Nb", "Fis")
interaction_results <- data.frame()

for (m in big_metrics) {
  for (gen_group in c("low", "high")) {
    df_sub <- d_gen %>%
      filter(Diversity.Type == m) %>%
      filter(if (gen_group == "low") Gen.interval <= gen_med else Gen.interval > gen_med)

    df_valid <- df_sub[!is.na(df_sub$HedgesG) & !is.na(df_sub$HedgesG.err) &
                         is.finite(df_sub$HedgesG) & is.finite(df_sub$HedgesG.err) &
                         df_sub$HedgesG.err > 0, ]

    n <- nrow(df_valid)
    if (n < 5) next

    arith <- mean(df_valid$HedgesG, na.rm = TRUE)
    mz <- metaztest(df_valid$HedgesG, df_valid$HedgesG.se)
    prop_neg <- mean(df_valid$HedgesG < 0, na.rm = TRUE)

    interaction_results <- rbind(interaction_results, data.frame(
      metric = m, gen_group = gen_group, N = n,
      gen_median = median(df_valid$Gen.interval, na.rm = TRUE),
      arith_mean = round(arith, 4),
      wt_mean = round(mz$Weighted_mean, 4),
      wt_p = mz$p, wt_sig = mz$p < 0.05,
      prop_negative = round(prop_neg, 3),
      stringsAsFactors = FALSE
    ))
  }
}

cat("Metric × generation group (median split) results:\n")
interaction_results %>%
  arrange(metric, gen_group) %>%
  print(row.names = FALSE)

write.csv(interaction_results, "tmp/ablation/metric_x_generation_mevfix.csv", row.names = FALSE)


# ============================================================================
# FIGURES
# ============================================================================

# Figure: binary splits
fig_binary <- binary_results %>%
  mutate(sig_shape = ifelse(mcmc_sig, 16, 1)) %>%
  ggplot(aes(x = factor(threshold), y = mcmc_mean,
             color = stratum, shape = stratum)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(ymin = mcmc_lower, ymax = mcmc_upper),
                width = 0.2, position = position_dodge(width = 0.4)) +
  geom_point(size = 3, position = position_dodge(width = 0.4)) +
  geom_text(aes(label = sprintf("N=%d", N), y = mcmc_upper + 0.02),
            size = 2.5, position = position_dodge(width = 0.4), vjust = 0) +
  scale_color_manual(values = c("low" = "#2166AC", "high" = "#B2182B"),
                     labels = c("low" = "≤ threshold", "high" = "> threshold")) +
  scale_shape_manual(values = c("low" = 16, "high" = 17),
                     labels = c("low" = "≤ threshold", "high" = "> threshold")) +
  labs(x = "Generation interval threshold",
       y = "MCMCglmm intercept (Hedges' g) ± 95% HPI",
       color = "Stratum", shape = "Stratum",
       title = "Signal by generation interval: all data",
       subtitle = "Does the decline come from low or high generation studies?") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

ggsave("tmp/ablation/fig_generation_binary_mevfix.pdf", fig_binary, width = 9, height = 6)
cat("\nSaved: tmp/ablation/fig_generation_binary_mevfix.pdf\n")

# Figure: quartiles
fig_quartile <- quartile_results %>%
  ggplot(aes(x = quartile, y = mcmc_mean)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(ymin = mcmc_lower, ymax = mcmc_upper),
                width = 0.2, color = "#B2182B") +
  geom_point(size = 3, color = "#B2182B") +
  geom_text(aes(label = sprintf("N=%d\nmed=%.0f gen", N, gen_median)),
            size = 2.8, vjust = -1.5) +
  labs(x = "Generation interval quartile",
       y = "MCMCglmm intercept (Hedges' g) ± 95% HPI",
       title = "Signal by generation interval quartile: all data") +
  theme_minimal(base_size = 11)

ggsave("tmp/ablation/fig_generation_quartile_mevfix.pdf", fig_quartile, width = 8, height = 5)
cat("Saved: tmp/ablation/fig_generation_quartile_mevfix.pdf\n")

# Figure: metric x generation interaction
fig_interaction <- interaction_results %>%
  ggplot(aes(x = metric, y = wt_mean, fill = gen_group)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_col(position = position_dodge(width = 0.7), width = 0.6, alpha = 0.8) +
  geom_text(aes(label = sprintf("N=%d", N),
                y = ifelse(wt_mean >= 0, wt_mean + 0.01, wt_mean - 0.01)),
            position = position_dodge(width = 0.7), size = 2.5,
            vjust = ifelse(interaction_results$wt_mean >= 0, 0, 1)) +
  scale_fill_manual(values = c("low" = "#2166AC", "high" = "#B2182B"),
                    labels = c("low" = paste0("≤ ", round(gen_med, 1), " gen"),
                               "high" = paste0("> ", round(gen_med, 1), " gen"))) +
  labs(x = "Diversity metric",
       y = "Weighted mean Hedges' g",
       fill = "Generation interval",
       title = "Per-metric signal split by generation interval",
       subtitle = sprintf("Split at median = %.1f generations", gen_med)) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom",
        axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("tmp/ablation/fig_metric_x_generation_mevfix.pdf", fig_interaction, width = 10, height = 6)
cat("Saved: tmp/ablation/fig_metric_x_generation_mevfix.pdf\n")

cat("\nDone!\n")
