## 06_aggregate_msprime.R
## Aggregate msprime simulation outputs into Shaw-style meta-analytic effect sizes.
##
## For each (scenario, replicate), takes per-row simulated M_early and M_recent,
## converts the simulated relative change into a synthetic Recent.Diversity on
## the data's actual scale, computes Hedges' g per row using the data's actual
## SDs and N's, and aggregates via inverse-variance weighting and arithmetic
## mean. Builds the sampling distribution of recovered effect sizes per
## scenario, and locates Shaw's published value within it.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(tidyr)
})

PROJ <- here::here()   # repo root (run from inside the gendivmeta repo)
NGL  <- file.path(PROJ, "nullgeneticloss")
DATA <- file.path(PROJ, "Supporting Data 3 (systematic review dataset)- Final Dataset.csv")

## ---- Load Shaw data and coerce numerics ----
d <- read.csv(DATA, check.names = TRUE, stringsAsFactors = FALSE)
for (col in c("Early.Sample.N", "Recent.Sample.N", "N.Loci",
              "Early.Diversity", "Recent.Diversity",
              "Early.Error", "Recent.Error")) {
  if (col %in% names(d)) d[[col]] <- suppressWarnings(as.numeric(d[[col]]))
}

## Impute SDs by metric group median when missing/zero
imp <- d %>%
  filter(Diversity.Type.Group %in% c("Group1", "Group2"),
         Early.Diversity > 0, Recent.Diversity > 0) %>%
  group_by(Diversity.Type.Group) %>%
  summarise(med_e = median(Early.Error[Early.Error > 0],  na.rm = TRUE),
            med_r = median(Recent.Error[Recent.Error > 0], na.rm = TRUE),
            .groups = "drop")

d <- d %>%
  left_join(imp, by = "Diversity.Type.Group") %>%
  mutate(SD_early  = ifelse(is.na(Early.Error)  | Early.Error  <= 0, med_e, Early.Error),
         SD_recent = ifelse(is.na(Recent.Error) | Recent.Error <= 0, med_r, Recent.Error))

## ---- Helper: per-row Hedges' g ----
compute_hedges <- function(M1, M2, SD1, SD2, N1, N2) {
  pooled <- sqrt(((N1 - 1) * SD1^2 + (N2 - 1) * SD2^2) / (N1 + N2 - 2))
  pooled <- pmax(pooled, 1e-9)
  d_es   <- (M2 - M1) / pooled
  J      <- 1 - 3 / (4 * (N1 + N2) - 9)
  g      <- J * d_es
  v      <- (N1 + N2) / (N1 * N2) + g^2 / (2 * (N1 + N2 - 2))
  list(g = g, var = v)
}

## ---- Read all msprime outputs ----
sim_files <- list.files(file.path(NGL, "tmp"),
                        pattern = "^msprime_results_.+\\.csv$",
                        full.names = TRUE)
cat(sprintf("Found %d msprime output files:\n", length(sim_files)))
for (f in sim_files) cat("  ", basename(f), "\n")

if (length(sim_files) == 0) {
  cat("\nNo simulation outputs yet. Run sim_msprime.py first.\n")
  quit(save = "no")
}

sim <- do.call(rbind, lapply(sim_files, function(f) {
  s <- read.csv(f, stringsAsFactors = FALSE)
  s
}))
cat(sprintf("\nLoaded %d rows of simulation results.\n", nrow(sim)))

## ---- Join sim onto Shaw rows by RowID ----
shaw_meta <- d %>%
  select(RowID, Early.Sample.N, Recent.Sample.N,
         Early.Diversity, Recent.Diversity,
         SD_early, SD_recent,
         Diversity.Type.Group, Marker.Type.Grouped, Gen.interval)

m <- sim %>%
  filter(!is.na(M_early_obs), !is.na(M_recent_obs),
         M_early_obs > 1e-9) %>%
  inner_join(shaw_meta, by = "RowID") %>%
  ## simulated relative change → applied to data scale
  mutate(sim_delta = (M_recent_obs - M_early_obs) / M_early_obs,
         synth_recent = Early.Diversity * (1 + sim_delta))

## ---- Per-row Hedges' g using data SDs and Ns ----
es <- compute_hedges(M1  = m$Early.Diversity,
                     M2  = m$synth_recent,
                     SD1 = m$SD_early,
                     SD2 = m$SD_recent,
                     N1  = m$Early.Sample.N,
                     N2  = m$Recent.Sample.N)
m$g    <- es$g
m$varg <- es$var
m$pct  <- 100 * m$sim_delta

## Drop pathological rows
ok <- is.finite(m$g) & is.finite(m$varg) & m$varg > 0 &
      is.finite(m$pct) & abs(m$pct) < 1000
m  <- m[ok, ]

cat(sprintf("\n%d clean per-row simulation results after joining.\n", nrow(m)))

## ---- Aggregate by (scenario, rep) ----
agg <- m %>%
  group_by(scenario, rep) %>%
  summarise(N            = n(),
            g_arith      = mean(g),
            g_weighted   = sum(g / varg) / sum(1 / varg),
            pct_arith    = mean(pct),
            pct_trim     = mean(pct[abs(pct) < 200]),
            pct_median   = median(pct),
            .groups = "drop")

## ---- Summary across reps ----
summ <- agg %>%
  group_by(scenario) %>%
  summarise(
    n_reps          = n(),
    g_w_mean        = mean(g_weighted),
    g_w_p025        = quantile(g_weighted, 0.025),
    g_w_p975        = quantile(g_weighted, 0.975),
    g_arith_mean    = mean(g_arith),
    pct_arith_mean  = mean(pct_arith),
    pct_arith_p025  = quantile(pct_arith, 0.025),
    pct_arith_p975  = quantile(pct_arith, 0.975),
    pct_trim_mean   = mean(pct_trim),
    pct_trim_p025   = quantile(pct_trim, 0.025),
    pct_trim_p975   = quantile(pct_trim, 0.975),
    .groups = "drop")
cat("\n--- msprime-based recovered effect sizes ---\n")
print(summ, digits = 3)

## ---- Locate Shaw's value within each scenario distribution ----
SHAW_G_FULL  <- -0.117
SHAW_G_CLEAN <- -0.084
SHAW_PCT     <- -1.40

placement <- summ %>%
  rowwise() %>%
  mutate(p_below_g  = mean(agg$g_weighted[agg$scenario == scenario] <= SHAW_G_CLEAN),
         p_below_pct = mean(agg$pct_trim[agg$scenario == scenario]  <= SHAW_PCT)) %>%
  ungroup()
cat("\n--- Probability under each scenario of recovering ≤ Shaw's observed value ---\n")
print(placement %>% select(scenario, g_w_mean, p_below_g,
                           pct_trim_mean, p_below_pct), digits = 3)

write.csv(agg, file.path(NGL, "tmp/msprime_meta_per_rep.csv"), row.names = FALSE)
write.csv(summ, file.path(NGL, "tmp/msprime_meta_summary.csv"), row.names = FALSE)
write.csv(placement, file.path(NGL, "tmp/msprime_meta_placement.csv"), row.names = FALSE)

## ---- Figures ----
theme_paper <- function() {
  theme_minimal(base_family = "serif") +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.ticks = element_line(color = "grey"),
          legend.position = "bottom")
}

agg$scenario <- factor(agg$scenario,
                       levels = unique(agg$scenario))

p_g <- ggplot(agg, aes(x = g_weighted)) +
  geom_histogram(bins = 30, fill = "grey60", color = "white", linewidth = 0.2) +
  geom_vline(xintercept = SHAW_G_CLEAN, color = "red",     linewidth = 0.7) +
  geom_vline(xintercept = SHAW_G_FULL,  color = "darkred", linewidth = 0.7,
             linetype = "dashed") +
  facet_wrap(~ scenario, scales = "free_y", ncol = 2) +
  labs(x = "Recovered weighted-mean Hedges' g",
       y = "Number of replicates",
       title = "msprime-simulated meta-analyses vs. Shaw observed",
       subtitle = sprintf("Solid red: Shaw clean g = %.3f. Dashed: full data g = %.3f",
                          SHAW_G_CLEAN, SHAW_G_FULL)) +
  theme_paper()
ggsave(file.path(NGL, "figs/msprime_g_distribution.pdf"), p_g, width = 8, height = 6)
ggsave(file.path(NGL, "figs/msprime_g_distribution.png"), p_g, width = 8, height = 6, dpi = 200)

p_pct <- ggplot(agg, aes(x = pct_trim)) +
  geom_histogram(bins = 30, fill = "grey60", color = "white", linewidth = 0.2) +
  geom_vline(xintercept = SHAW_PCT, color = "red",   linewidth = 0.7) +
  geom_vline(xintercept = 0,        color = "navy", linewidth = 0.5,
             linetype = "dotted") +
  facet_wrap(~ scenario, scales = "free_y", ncol = 2) +
  labs(x = "Recovered arithmetic-mean % change (trimmed)",
       y = "Number of replicates",
       title = "msprime-simulated % change vs. Shaw observed",
       subtitle = sprintf("Red: Shaw clean π/He = %g%%", SHAW_PCT)) +
  theme_paper()
ggsave(file.path(NGL, "figs/msprime_pct_distribution.pdf"), p_pct, width = 8, height = 6)
ggsave(file.path(NGL, "figs/msprime_pct_distribution.png"), p_pct, width = 8, height = 6, dpi = 200)

cat("\nDone. Figures in figs/, summaries in tmp/.\n")
