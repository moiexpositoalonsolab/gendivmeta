## analysis-ablation-pctchange_locise.R (E0, 2026-10-25): copy of analysis-ablation-pctchange.R with compute_diversity_change_locise() (loci-based SE) and _locise outputs; otherwise unchanged (nitt 110000). setwd(here::here()) resolves to gendivmeta/.
#!/usr/bin/env Rscript
#
# Ablation analysis using PERCENTAGE CHANGE as the primary outcome.
#
# Percentage change is more biologically interpretable than Hedges' g,
# and this script parallels the Hedges' g ablation experiments in
# analysis-ablation.R and analysis-ablation-generations.R.
#
# Strategy:
# 1. For three key subsets (pi+He, AR+A, all clean), compute diversity change
# 2. For each subset, run: arithmetic mean, weighted z-test, MCMCglmm
# 3. Split by generation interval thresholds (1, 2, 5, 10, 20) and quartiles
# 4. Save tables and produce figures
#
# Output: tables + plots saved to tmp/ablation/
#

library(dplyr)
library(tidyr)
library(MCMCglmm)
library(coda)
library(ggplot2)
library(cowplot)

# Setup
setwd(here::here())
source("Response-functions.R"); source("Response-functions-locise.R")
compute_diversity_change <- compute_diversity_change_locise  # E0: loci-based SE
set.seed(20261024)
dir.create("tmp/ablation", showWarnings = FALSE, recursive = TRUE)

# ============================================================================
# DATA LOADING (mirrors analysis-ablation.R)
# ============================================================================
cat("=== Loading data ===\n")
d <- read.csv("Supporting Data 3 (systematic review dataset)- Final Dataset.csv") %>%
  dplyr::mutate(Common.Name = ifelse(Common.Name == "maize", "Maize", Common.Name))

d$Early.Sample.N <- as.numeric(d$Early.Sample.N)
d$Recent.Sample.N <- as.numeric(d$Recent.Sample.N)
d$Gen.interval <- as.numeric(d$Gen.interval)
d$Interval <- as.numeric(d$Interval)
d$N.Loci <- as.numeric(d$N.Loci)
d$observation <- 1:nrow(d)
d$M.Gen.interval <- d$Gen.interval - median(d$Gen.interval, na.rm = TRUE)
d$M.Year.Midpoint <- d$Year.Midpoint - median(d$Year.Midpoint, na.rm = TRUE)

cat("Total observations:", nrow(d), "\n\n")

shaw_prior <- list(
  R = list(V = 1, nu = 0.002),
  G = list(G1 = list(V = 1, nu = 0.002))
)

# ============================================================================
# SUBSET DEFINITIONS (mirrors Response-GlobalMetaAnalysisGenetics.Rmd)
# ============================================================================

# pi + He clean subset (He requires Error.Type in SD/SE, then concatenate)
make_piHe <- function(df) {
  df_pi <- df %>%
    dplyr::filter(Diversity.Type == "pi") %>%
    dplyr::filter(Statistical.Method == 2) %>%
    dplyr::filter(is.na(Domestic.Pest.Pathogen.Status)) %>%
    dplyr::filter(Genome == "Nuclear") %>%
    dplyr::filter(is.na(Extreme.Value))

  df_He <- df %>%
    dplyr::filter(Diversity.Type == "He") %>%
    dplyr::filter(Error.Type %in% c("SD", "SE")) %>%
    dplyr::filter(Statistical.Method == 2) %>%
    dplyr::filter(is.na(Domestic.Pest.Pathogen.Status)) %>%
    dplyr::filter(Genome == "Nuclear") %>%
    dplyr::filter(is.na(Extreme.Value))

  rbind(df_pi, df_He)
}

# AR + A clean subset
make_ARA <- function(df) {
  df %>%
    dplyr::filter(Diversity.Type %in% c("AR", "A")) %>%
    dplyr::filter(Statistical.Method == 2) %>%
    dplyr::filter(is.na(Domestic.Pest.Pathogen.Status)) %>%
    dplyr::filter(Genome == "Nuclear") %>%
    dplyr::filter(is.na(Extreme.Value))
}

# All data (no filtering)
make_all <- function(df) df

# ============================================================================
# HELPER: compute percentage change and attach back to original data
# ============================================================================
prepare_pct <- function(df_sub) {
  # compute_diversity_change returns only selected columns (same row order)
  dc <- compute_diversity_change(df_sub)

  # Attach key columns back
  dc$Gen.interval <- df_sub$Gen.interval
  dc$PaperID <- df_sub$PaperID
  dc$Binomen.rotl <- df_sub$Binomen.rotl
  dc$Diversity.Type <- df_sub$Diversity.Type
  dc$observation <- df_sub$observation

  # Remove rows with missing or infinite Percent.Change / SE
  dc <- dc[!is.na(dc$Percent.Change) & !is.na(dc$SE.Percent.Change) &
             is.finite(dc$Percent.Change) & is.finite(dc$SE.Percent.Change) &
             dc$SE.Percent.Change > 0, ]
  dc
}

# ============================================================================
# HELPER: run all three analyses on a prepared pct-change data frame
# ============================================================================
run_pct_analysis <- function(dc, label) {
  n_obs <- nrow(dc)
  if (n_obs < 5) return(NULL)

  n_species <- length(unique(dc$Binomen.rotl))
  n_papers <- length(unique(dc$PaperID))

  # 1. Arithmetic mean
  arith_mean <- mean(dc$Percent.Change, na.rm = TRUE)
  arith_se <- sd(dc$Percent.Change, na.rm = TRUE) / sqrt(n_obs)
  arith_lower <- arith_mean - 1.96 * arith_se
  arith_upper <- arith_mean + 1.96 * arith_se
  arith_p <- 2 * pnorm(-abs(arith_mean / arith_se))

  # 2. Inverse-variance weighted z-test
  mz <- metaztest(dc$Percent.Change, dc$SE.Percent.Change)

  # 3. MCMCglmm on Percent.Change with SE.Percent.Change
  mcmc_mean <- mcmc_lower <- mcmc_upper <- mcmc_pMCMC <- NA
  dc$var <- dc$SE.Percent.Change^2
  dc_mcmc <- dc[!is.na(dc$PaperID), ]

  if (nrow(dc_mcmc) >= 10) {
    tryCatch({
      mod <- MCMCglmm(
        Percent.Change ~ 1,
        random = ~PaperID,
        data = dc_mcmc,
        mev = dc_mcmc$var,
        verbose = FALSE,
        prior = shaw_prior,
        nitt = 110000, burnin = 10000, thin = 100
      )
      s <- summary(mod)$solutions
      mcmc_mean <- s[1, "post.mean"]
      mcmc_lower <- s[1, "l-95% CI"]
      mcmc_upper <- s[1, "u-95% CI"]
      mcmc_pMCMC <- s[1, "pMCMC"]
    }, error = function(e) {
      cat(sprintf("  MCMCglmm failed for '%s': %s\n", label, e$message))
    })
  }

  data.frame(
    label = label,
    N = n_obs,
    N_species = n_species,
    N_papers = n_papers,
    gen_median = median(dc$Gen.interval, na.rm = TRUE),
    gen_mean = mean(dc$Gen.interval, na.rm = TRUE),
    arith_mean_pct = arith_mean,
    arith_se_pct = arith_se,
    arith_lower_pct = arith_lower,
    arith_upper_pct = arith_upper,
    arith_p = arith_p,
    arith_sig = arith_p < 0.05,
    wt_mean_pct = mz$Weighted_mean,
    wt_se_pct = mz$SE_mean,
    wt_lower_pct = mz$CI_lower,
    wt_upper_pct = mz$CI_upper,
    wt_z = mz$z,
    wt_p = mz$p,
    wt_sig = mz$p < 0.05,
    mcmc_mean_pct = mcmc_mean,
    mcmc_lower_pct = mcmc_lower,
    mcmc_upper_pct = mcmc_upper,
    mcmc_pMCMC = mcmc_pMCMC,
    mcmc_sig = if (!is.na(mcmc_lower) && !is.na(mcmc_upper)) mcmc_lower > 0 | mcmc_upper < 0 else NA,
    prop_negative = mean(dc$Percent.Change < 0, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}

# ============================================================================
# Project theme for figures
# ============================================================================
theme_project <- function() {
  theme_minimal(base_family = "serif") +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.ticks = element_line(color = "grey"),
      axis.ticks.length = unit(0.1, "cm"),
      legend.position = "bottom"
    )
}


# ============================================================================
# PART 1: OVERALL RESULTS FOR THREE KEY SUBSETS
# ============================================================================
cat("==========================================================\n")
cat("PART 1: PERCENTAGE CHANGE BY SUBSET\n")
cat("==========================================================\n\n")

subsets <- list(
  "pi+He (clean)" = make_piHe,
  "AR+A (clean)" = make_ARA,
  "All data" = make_all
)

subset_results <- data.frame()
pct_data_list <- list()  # store prepared data for later use

for (sname in names(subsets)) {
  cat(sprintf("--- %s ---\n", sname))
  df_sub <- subsets[[sname]](d)
  cat(sprintf("  Raw rows: %d\n", nrow(df_sub)))

  dc <- prepare_pct(df_sub)
  cat(sprintf("  Valid pct-change rows: %d\n", nrow(dc)))
  pct_data_list[[sname]] <- dc

  r <- run_pct_analysis(dc, sname)
  if (!is.null(r)) {
    subset_results <- rbind(subset_results, r)
    cat(sprintf("  Arith mean: %.2f%% +/- %.2f%%\n", r$arith_mean_pct, r$arith_se_pct))
    cat(sprintf("  Weighted z: %.2f%% (P=%.2e, %s)\n",
                r$wt_mean_pct, r$wt_p, ifelse(r$wt_sig, "SIG", "ns")))
    cat(sprintf("  MCMCglmm:   %.2f%% [%.2f, %.2f] (pMCMC=%.3f, %s)\n",
                r$mcmc_mean_pct, r$mcmc_lower_pct, r$mcmc_upper_pct,
                r$mcmc_pMCMC, ifelse(!is.na(r$mcmc_sig) && r$mcmc_sig, "SIG", "ns")))
    cat(sprintf("  Prop negative: %.1f%%\n\n", r$prop_negative * 100))
  }
}

cat("\n--- SUBSET RESULTS TABLE ---\n")
print(subset_results %>%
        mutate(across(where(is.numeric), ~round(., 4))),
      row.names = FALSE)

write.csv(subset_results, "tmp/ablation/pctchange_by_subset_locise.csv", row.names = FALSE)
cat("Saved: tmp/ablation/pctchange_by_subset_locise.csv\n\n")


# ============================================================================
# PART 2: GENERATION INTERVAL STRATA (BINARY SPLITS + QUARTILES)
# ============================================================================
cat("==========================================================\n")
cat("PART 2: GENERATION INTERVAL STRATA\n")
cat("==========================================================\n\n")

thresholds <- c(1, 2, 5, 10, 20)

run_gen_strata <- function(dc, subset_label) {
  dc_gen <- dc[!is.na(dc$Gen.interval), ]
  cat(sprintf("  %s: %d rows with Gen.interval\n", subset_label, nrow(dc_gen)))

  # --- Binary splits ---
  binary_results <- data.frame()
  for (thr in thresholds) {
    low <- dc_gen %>% filter(Gen.interval <= thr)
    high <- dc_gen %>% filter(Gen.interval > thr)

    r_low <- run_pct_analysis(low, sprintf("<=%d gen", thr))
    r_high <- run_pct_analysis(high, sprintf(">%d gen", thr))

    if (!is.null(r_low)) {
      r_low$threshold <- thr
      r_low$stratum <- "low"
      binary_results <- rbind(binary_results, r_low)
    }
    if (!is.null(r_high)) {
      r_high$threshold <- thr
      r_high$stratum <- "high"
      binary_results <- rbind(binary_results, r_high)
    }
  }

  # --- Quartile splits ---
  qbreaks <- quantile(dc_gen$Gen.interval, probs = c(0, 0.25, 0.5, 0.75, 1), na.rm = TRUE)
  cat(sprintf("  Quartile breaks: %s\n", paste(round(qbreaks, 1), collapse = ", ")))

  dc_gen$gen_quartile <- cut(dc_gen$Gen.interval,
                              breaks = c(-Inf, qbreaks[2:4], Inf),
                              labels = c("Q1 (lowest)", "Q2", "Q3", "Q4 (highest)"),
                              include.lowest = TRUE)

  quartile_results <- data.frame()
  for (q in levels(dc_gen$gen_quartile)) {
    df_q <- dc_gen %>% filter(gen_quartile == q)
    r <- run_pct_analysis(df_q, q)
    if (!is.null(r)) {
      r$quartile <- q
      quartile_results <- rbind(quartile_results, r)
    }
  }

  list(binary = binary_results, quartile = quartile_results)
}

# --- pi+He ---
cat("\n=== pi+He generation strata ===\n")
piHe_strata <- run_gen_strata(pct_data_list[["pi+He (clean)"]], "pi+He")

cat("\n  Binary split results (pi+He):\n")
piHe_strata$binary %>%
  select(label, N, gen_median, arith_mean_pct, wt_mean_pct, wt_p, wt_sig,
         mcmc_mean_pct, mcmc_lower_pct, mcmc_upper_pct, mcmc_pMCMC, mcmc_sig, prop_negative) %>%
  mutate(across(where(is.numeric), ~round(., 4))) %>%
  print(row.names = FALSE)

cat("\n  Quartile results (pi+He):\n")
piHe_strata$quartile %>%
  select(label, N, gen_median, arith_mean_pct, wt_mean_pct, wt_p, wt_sig,
         mcmc_mean_pct, mcmc_lower_pct, mcmc_upper_pct, mcmc_pMCMC, mcmc_sig, prop_negative) %>%
  mutate(across(where(is.numeric), ~round(., 4))) %>%
  print(row.names = FALSE)

# Combine binary + quartile for CSV
piHe_gen_all <- bind_rows(
  piHe_strata$binary %>% mutate(split_type = "binary"),
  piHe_strata$quartile %>% mutate(split_type = "quartile", threshold = NA, stratum = quartile)
)
write.csv(piHe_gen_all, "tmp/ablation/pctchange_by_generation_piHe_locise.csv", row.names = FALSE)
cat("Saved: tmp/ablation/pctchange_by_generation_piHe_locise.csv\n")

# --- AR+A ---
cat("\n=== AR+A generation strata ===\n")
ARA_strata <- run_gen_strata(pct_data_list[["AR+A (clean)"]], "AR+A")

cat("\n  Binary split results (AR+A):\n")
ARA_strata$binary %>%
  select(label, N, gen_median, arith_mean_pct, wt_mean_pct, wt_p, wt_sig,
         mcmc_mean_pct, mcmc_lower_pct, mcmc_upper_pct, mcmc_pMCMC, mcmc_sig, prop_negative) %>%
  mutate(across(where(is.numeric), ~round(., 4))) %>%
  print(row.names = FALSE)

cat("\n  Quartile results (AR+A):\n")
ARA_strata$quartile %>%
  select(label, N, gen_median, arith_mean_pct, wt_mean_pct, wt_p, wt_sig,
         mcmc_mean_pct, mcmc_lower_pct, mcmc_upper_pct, mcmc_pMCMC, mcmc_sig, prop_negative) %>%
  mutate(across(where(is.numeric), ~round(., 4))) %>%
  print(row.names = FALSE)

ARA_gen_all <- bind_rows(
  ARA_strata$binary %>% mutate(split_type = "binary"),
  ARA_strata$quartile %>% mutate(split_type = "quartile", threshold = NA, stratum = quartile)
)
write.csv(ARA_gen_all, "tmp/ablation/pctchange_by_generation_ARA_locise.csv", row.names = FALSE)
cat("Saved: tmp/ablation/pctchange_by_generation_ARA_locise.csv\n")


# ============================================================================
# PART 3: FIGURES
# ============================================================================
cat("\n\n==========================================================\n")
cat("PART 3: FIGURES\n")
cat("==========================================================\n\n")

# Helper to make the generation binary-split figure
make_gen_figure <- function(binary_df, title_suffix) {
  # Determine significance-based colors
  plot_df <- binary_df %>%
    mutate(
      sig_color = case_when(
        !is.na(mcmc_sig) & mcmc_sig & mcmc_mean_pct < 0 ~ "red",
        !is.na(mcmc_sig) & mcmc_sig & mcmc_mean_pct > 0 ~ "navy",
        TRUE ~ "grey"
      ),
      stratum_label = ifelse(stratum == "low",
                             paste0("\u2264", threshold, " gen"),
                             paste0(">", threshold, " gen")),
      threshold_f = factor(threshold, levels = sort(unique(threshold)))
    )

  # Order stratum labels by threshold and stratum
  plot_df <- plot_df %>%
    arrange(threshold, desc(stratum)) %>%
    mutate(stratum_label = factor(stratum_label, levels = unique(stratum_label)))

  p <- ggplot(plot_df, aes(x = stratum_label, y = mcmc_mean_pct)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbar(aes(ymin = mcmc_lower_pct, ymax = mcmc_upper_pct),
                  width = 0.25, color = "grey40") +
    geom_point(aes(color = sig_color), size = 3.5) +
    geom_text(aes(label = sprintf("N=%d", N)),
              size = 2.8, vjust = -1.8, color = "grey30") +
    scale_color_identity() +
    coord_flip() +
    labs(
      x = "Generation interval stratum",
      y = "MCMCglmm posterior mean % change [95% HPI]",
      title = paste0("Percentage diversity change by generation interval: ", title_suffix)
    ) +
    theme_project()

  p
}

# --- pi+He figure ---
if (nrow(piHe_strata$binary) > 0) {
  fig_piHe <- make_gen_figure(piHe_strata$binary, "pi + He (clean)")
  ggsave("tmp/ablation/fig_pctchange_generation_piHe_locise.pdf", fig_piHe,
         width = 9, height = 6)
  cat("Saved: tmp/ablation/fig_pctchange_generation_piHe_locise.pdf\n")
}

# --- AR+A figure ---
if (nrow(ARA_strata$binary) > 0) {
  fig_ARA <- make_gen_figure(ARA_strata$binary, "AR + A (clean)")
  ggsave("tmp/ablation/fig_pctchange_generation_ARA_locise.pdf", fig_ARA,
         width = 9, height = 6)
  cat("Saved: tmp/ablation/fig_pctchange_generation_ARA_locise.pdf\n")
}


# ============================================================================
# SUMMARY
# ============================================================================
cat("\n\n==========================================================\n")
cat("SUMMARY OF KEY RESULTS\n")
cat("==========================================================\n\n")

cat("Overall percentage change by subset:\n")
subset_results %>%
  select(label, N, arith_mean_pct, wt_mean_pct, wt_p, wt_sig,
         mcmc_mean_pct, mcmc_pMCMC, mcmc_sig, prop_negative) %>%
  mutate(across(where(is.numeric), ~round(., 4))) %>%
  print(row.names = FALSE)

cat("\npi+He binary splits:\n")
piHe_strata$binary %>%
  select(label, N, wt_mean_pct, wt_p, wt_sig,
         mcmc_mean_pct, mcmc_pMCMC, mcmc_sig) %>%
  mutate(across(where(is.numeric), ~round(., 4))) %>%
  print(row.names = FALSE)

cat("\nAR+A binary splits:\n")
ARA_strata$binary %>%
  select(label, N, wt_mean_pct, wt_p, wt_sig,
         mcmc_mean_pct, mcmc_pMCMC, mcmc_sig) %>%
  mutate(across(where(is.numeric), ~round(., 4))) %>%
  print(row.names = FALSE)

cat("\n\nFiles saved:\n")
cat("  tmp/ablation/pctchange_by_subset_locise.csv\n")
cat("  tmp/ablation/pctchange_by_generation_piHe_locise.csv\n")
cat("  tmp/ablation/pctchange_by_generation_ARA_locise.csv\n")
cat("  tmp/ablation/fig_pctchange_generation_piHe_locise.pdf\n")
cat("  tmp/ablation/fig_pctchange_generation_ARA_locise.pdf\n")
cat("\nDone!\n")
