## 10_row_level_inversion.R
## Per-row Bayesian inversion over the existing SMM sweep grid.
##
## 08_aggregate_micro.R assumes every row shares the same (Ne_anc, change_c) —
## a uniform-parameter scenario. This script instead uses each row's OWN
## 15-realization simulated distribution, at each of the 28 (Ne_anc x
## change_c) grid cells already computed in tmp/micro_sweep_Ne*.csv, as an
## empirical likelihood for that row's OWN observed % change. That gives a
## per-row posterior over (Ne, true decline) instead of forcing one shared
## pair on the whole dataset, and pooling those posteriors across rows gives
## the dataset-implied *distribution* of Ne and decline, heterogeneity and
## all — no new simulation required.
##
## Likelihood:  obs_pct_i ~ Normal(mean_sim_i(Ne,c), sqrt(sd_sim_i(Ne,c)^2 + tech_sd^2))
##   mean_sim_i/sd_sim_i: that row's own 15 sim reps at cell (Ne,c) — already
##     reflects that row's real n_loci, sample sizes, Gen.interval, He calibration.
##   tech_sd: technical/measurement-noise floor, estimated empirically from
##     rows with Gen.interval <= 1 (true population change over <=1 generation
##     is negligible, so their observed spread is close to a pure noise floor).
## Prior: flat over the 28 grid cells (explicit v1 simplification — see log).
##
## Run from nullgeneticloss/ root:  Rscript R/10_row_level_inversion.R

suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(tidyr)
})

NGL  <- "."
DATA <- file.path("..", "Supporting Data 3 (systematic review dataset)- Final Dataset.csv")
SD_FLOOR <- 0.5   # numerical floor on within-cell replicate SD (percent)

## ---- Observed data ----
d <- read.csv(DATA, check.names = TRUE, stringsAsFactors = FALSE)
for (col in c("Early.Diversity","Recent.Diversity","Gen.interval","Early.Ne","Recent.Ne"))
  d[[col]] <- suppressWarnings(as.numeric(d[[col]]))
d$obs_pct <- 100 * (d$Recent.Diversity - d$Early.Diversity) / d$Early.Diversity

obs <- d %>%
  filter(is.finite(obs_pct), abs(obs_pct) < 200) %>%
  select(RowID, obs_pct, Gen.interval, Diversity.Type.Group, Red.List.status,
         Early.Ne, Recent.Ne, Binomen.rotl)

tech_sd <- IQR(obs$obs_pct[obs$Gen.interval <= 1], na.rm = TRUE) / 1.349
cat(sprintf("Empirical technical-noise SD floor (rows Gen.interval<=1, n=%d): %.2f%%\n",
            sum(obs$Gen.interval <= 1, na.rm = TRUE), tech_sd))

## ---- SMM sweep: per-row per-cell mean/sd across the 15 reps ----
sim_files <- list.files("tmp", pattern = "^micro_sweep_Ne.*\\.csv$", full.names = TRUE)
stopifnot(length(sim_files) > 0)
sim <- do.call(rbind, lapply(sim_files, read.csv, stringsAsFactors = FALSE)) %>%
  filter(is.finite(pct_change_sim), abs(pct_change_sim) < 200)

cell <- sim %>%
  group_by(RowID, Ne_anc, change_c) %>%
  summarise(mean_sim = mean(pct_change_sim),
            sd_sim   = sd(pct_change_sim),
            n_reps   = n(), .groups = "drop") %>%
  ## n_reps==1 (or occasionally 0 valid reps upstream) leaves sd_sim NA;
  ## treat those cells as floor-width rather than letting NA poison the row
  mutate(sd_sim = ifelse(is.na(sd_sim) | n_reps < 2, SD_FLOOR, pmax(sd_sim, SD_FLOOR)))

## ---- Likelihood + posterior (flat prior over grid cells present per row) ----
post <- cell %>%
  inner_join(obs, by = "RowID") %>%
  mutate(sd_eff = sqrt(sd_sim^2 + tech_sd^2),
         loglik = dnorm(obs_pct, mean = mean_sim, sd = sd_eff, log = TRUE)) %>%
  filter(is.finite(loglik)) %>%
  group_by(RowID) %>%
  mutate(n_cells_i = n(),
         loglik0 = loglik - max(loglik),
         w = exp(loglik0) / sum(exp(loglik0)),
         entropy = -sum(w * log(w + 1e-300)) / log(n_cells_i)) %>%
  ungroup()

cat(sprintf("Rows with posteriors: %d | grid cells/row: median %d, range %d-%d\n",
            n_distinct(post$RowID), median(post$n_cells_i),
            min(post$n_cells_i), max(post$n_cells_i)))

write.csv(post %>% select(RowID, Ne_anc, change_c, mean_sim, sd_sim, sd_eff, w),
          file.path(NGL, "tmp/row_posterior_grid.csv"), row.names = FALSE)

## ---- Per-row summary ----
row_summary <- post %>%
  group_by(RowID) %>%
  summarise(
    Binomen.rotl          = first(Binomen.rotl),
    Diversity.Type.Group  = first(Diversity.Type.Group),
    Red.List.status       = first(Red.List.status),
    Gen.interval          = first(Gen.interval),
    Early.Ne              = first(Early.Ne),
    Recent.Ne             = first(Recent.Ne),
    obs_pct               = first(obs_pct),
    entropy               = first(entropy),
    post_mean_logNe       = sum(w * log10(Ne_anc)),
    post_mean_change      = sum(w * change_c),
    map_Ne                = Ne_anc[which.max(w)],
    map_change            = change_c[which.max(w)],
    p_decline_ge25        = sum(w[change_c <= -0.25]),
    p_decline_ge50        = sum(w[change_c <= -0.5]),
    p_growth              = sum(w[change_c > 0]),
    .groups = "drop")

write.csv(row_summary, file.path(NGL, "tmp/row_posterior_summary.csv"), row.names = FALSE)

cat(sprintf("\nRow informativeness (entropy, 0=peaked 1=uniform/flat): median %.2f, %% rows entropy>0.9: %.1f%%\n",
            median(row_summary$entropy), 100*mean(row_summary$entropy > 0.9)))

## ---- Pooled (dataset-level) marginal: equal-weight average of per-row posteriors ----
## denominator fixed at the total row count (not per-cell n()), since a
## handful of rows are missing 1-3 of the 28 cells (dropped non-finite loglik)
n_rows_total <- n_distinct(post$RowID)
pooled <- post %>%
  group_by(Ne_anc, change_c) %>%
  summarise(pooled_mass = sum(w) / n_rows_total, .groups = "drop")
stopifnot(abs(sum(pooled$pooled_mass) - 1) < 1e-6)

marg_change <- pooled %>% group_by(change_c) %>% summarise(mass = sum(pooled_mass), .groups = "drop") %>%
  mutate(decline_pct = -change_c * 100) %>% arrange(decline_pct)
marg_Ne <- pooled %>% group_by(Ne_anc) %>% summarise(mass = sum(pooled_mass), .groups = "drop") %>%
  arrange(Ne_anc)

write.csv(pooled,      file.path(NGL, "tmp/pooled_posterior_grid.csv"), row.names = FALSE)
write.csv(marg_change, file.path(NGL, "tmp/pooled_marginal_change.csv"), row.names = FALSE)
write.csv(marg_Ne,     file.path(NGL, "tmp/pooled_marginal_Ne.csv"), row.names = FALSE)

cat("\n--- Pooled marginal over true decline (equal weight per row) ---\n")
print(as.data.frame(marg_change), digits = 3)
cat("\n--- Pooled marginal over ancestral Ne ---\n")
print(as.data.frame(marg_Ne), digits = 3)

## ---- Validation: rows with a directly reported Ne ----
val <- row_summary %>%
  mutate(reported_Ne = ifelse(is.finite(Early.Ne) & Early.Ne > 0, Early.Ne,
                        ifelse(is.finite(Recent.Ne) & Recent.Ne > 0, Recent.Ne, NA))) %>%
  filter(is.finite(reported_Ne))
cat(sprintf("\nRows with a directly reported Ne (validation subset): %d\n", nrow(val)))
if (nrow(val) > 5) {
  ct <- suppressWarnings(cor.test(log10(val$reported_Ne), val$post_mean_logNe, method = "spearman"))
  cat(sprintf("Spearman rho(reported log10 Ne, posterior mean log10 Ne) = %.3f, p = %.3g\n",
              ct$estimate, ct$p.value))
}

## ---- Stratify decline signal by IUCN Red List status ----
rl_order <- c("LC","NT","VU","EN","CR","DD","EX")
by_redlist <- row_summary %>%
  filter(!is.na(Red.List.status), Red.List.status %in% rl_order) %>%
  mutate(Red.List.status = factor(Red.List.status, levels = rl_order)) %>%
  group_by(Red.List.status) %>%
  summarise(n = n(), mean_p_decline_ge50 = mean(p_decline_ge50),
            mean_p_decline_ge25 = mean(p_decline_ge25), .groups = "drop")
write.csv(by_redlist, file.path(NGL, "tmp/decline_by_redlist.csv"), row.names = FALSE)
cat("\n--- Mean per-row P(true decline >=50%) by Red List status ---\n")
print(as.data.frame(by_redlist), digits = 3)

## ---- Figures ----
theme_paper <- function()
  theme_minimal(base_family = "serif") +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.ticks = element_line(color = "grey"), legend.position = "right")

n_change <- n_distinct(pooled$change_c); n_Ne <- n_distinct(pooled$Ne_anc)

p1 <- ggplot(pooled, aes(x = factor(-change_c*100), y = factor(Ne_anc), fill = pooled_mass)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(name = "Pooled\nposterior\nmass") +
  labs(x = "True population-size decline (%)  [negative = growth]", y = "Ancestral Ne",
       title = "Dataset-implied joint posterior over (Ne, true decline)",
       subtitle = sprintf("Equal-weight pooling across %d rows; flat prior = %.3f per cell",
                           n_distinct(post$RowID), 1/(n_change*n_Ne))) +
  theme_paper()
ggsave(file.path(NGL, "figs/pooled_posterior_heatmap.pdf"), p1, width = 7.5, height = 4.5)
ggsave(file.path(NGL, "figs/pooled_posterior_heatmap.png"), p1, width = 7.5, height = 4.5, dpi = 200)

p2 <- ggplot(marg_change, aes(x = decline_pct, y = mass)) +
  geom_hline(yintercept = 1/n_change, linetype = "dashed", color = "grey40") +
  geom_col(fill = "#2166ac", width = diff(range(marg_change$decline_pct))/(n_change*1.5)) +
  labs(x = "True population-size decline (%)  [negative = growth]", y = "Pooled posterior mass",
       title = "Dataset-implied marginal distribution of true decline",
       subtitle = "Dashed line = flat-prior reference (uniform over the 7 swept values)") +
  theme_paper()
ggsave(file.path(NGL, "figs/pooled_marginal_change.pdf"), p2, width = 7, height = 4.5)
ggsave(file.path(NGL, "figs/pooled_marginal_change.png"), p2, width = 7, height = 4.5, dpi = 200)

p3 <- ggplot(marg_Ne, aes(x = factor(Ne_anc), y = mass)) +
  geom_hline(yintercept = 1/n_Ne, linetype = "dashed", color = "grey40") +
  geom_col(fill = "#08306b", width = .6) +
  labs(x = "Ancestral Ne", y = "Pooled posterior mass",
       title = "Dataset-implied marginal distribution of ancestral Ne",
       subtitle = "Dashed line = flat-prior reference (uniform over the 4 swept values)") +
  theme_paper()
ggsave(file.path(NGL, "figs/pooled_marginal_Ne.pdf"), p3, width = 6, height = 4.5)
ggsave(file.path(NGL, "figs/pooled_marginal_Ne.png"), p3, width = 6, height = 4.5, dpi = 200)

p4 <- ggplot(row_summary, aes(x = entropy)) +
  geom_histogram(bins = 30, fill = "#4f9bd8", color = "white") +
  labs(x = "Per-row posterior entropy (0 = peaked/informative, 1 = flat/uninformative)",
       y = "Number of rows",
       title = "Most individual rows carry little information about (Ne, decline)",
       subtitle = sprintf("Median entropy %.2f; %.0f%% of rows > 0.9",
                           median(row_summary$entropy), 100*mean(row_summary$entropy > 0.9))) +
  theme_paper()
ggsave(file.path(NGL, "figs/row_informativeness_hist.pdf"), p4, width = 7, height = 4.5)
ggsave(file.path(NGL, "figs/row_informativeness_hist.png"), p4, width = 7, height = 4.5, dpi = 200)

if (nrow(val) > 5) {
  p5 <- ggplot(val, aes(x = log10(reported_Ne), y = post_mean_logNe)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey50") +
    geom_point(alpha = .6, color = "#2166ac") +
    geom_smooth(method = "lm", se = TRUE, color = "firebrick", linewidth = .6) +
    labs(x = "log10(reported Ne) [study's own estimate]",
         y = "Posterior-weighted mean log10(Ne) [this model]",
         title = "Validation: rows with a directly reported Ne",
         subtitle = sprintf("n=%d; dotted line = 1:1", nrow(val))) +
    theme_paper()
  ggsave(file.path(NGL, "figs/ne_validation_scatter.pdf"), p5, width = 6, height = 5)
  ggsave(file.path(NGL, "figs/ne_validation_scatter.png"), p5, width = 6, height = 5, dpi = 200)
}

p6 <- ggplot(by_redlist, aes(x = Red.List.status, y = mean_p_decline_ge50)) +
  geom_col(fill = "#762a83") +
  labs(x = "IUCN Red List status", y = "Mean per-row P(true decline ≥ 50%)",
       title = "Inferred decline signal by conservation status",
       subtitle = "If informative, should rise CR/EN > VU/NT > LC") +
  theme_paper()
ggsave(file.path(NGL, "figs/decline_by_redlist.pdf"), p6, width = 6.5, height = 4.5)
ggsave(file.path(NGL, "figs/decline_by_redlist.png"), p6, width = 6.5, height = 4.5, dpi = 200)

cat("\nDone. Wrote tmp/row_posterior_{grid,summary}.csv, tmp/pooled_*.csv, tmp/decline_by_redlist.csv,\n",
    "figs/pooled_posterior_heatmap.*, figs/pooled_marginal_{change,Ne}.*, figs/row_informativeness_hist.*,\n",
    "figs/ne_validation_scatter.* (if applicable), figs/decline_by_redlist.*\n")
