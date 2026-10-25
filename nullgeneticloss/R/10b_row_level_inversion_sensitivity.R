## 10b_row_level_inversion_sensitivity.R
## Sensitivity of the per-row Bayesian inversion (R/10_row_level_inversion.R)
## to the technical-noise floor tech_sd added in quadrature to each row's
## simulated replicate SD. Same likelihood, prior, grid and filters as script 10;
## the sweep is read once and the posterior is recomputed for every floor.
## (F9 agent, 2026-10-24.)
##
## Floors (percent): fixed 0, 4, 8.66, 12, 16; plus empirical IQR/1.349 of
## rows with Gen.interval <= 0.5, <= 1 (= script 10 baseline), <= 2 (same row
## filter as script 10: all groups, |pct| < 200); plus a "net" floor = the
## <=1-generation empirical SD-equivalent minus (in quadrature) the simulated
## sampling SD of the same rows under the stable SMM cell (Ne=2000, c=0),
## i.e. the part of the short-interval spread that the SMM sampling model
## does not already contain.
##
## Run from nullgeneticloss/:  Rscript R/10b_row_level_inversion_sensitivity.R
## Outputs: tmp/row_inversion_sens_<label>.csv (per-row summary per floor),
##          tmp/row_inversion_sensitivity_summary.csv (one row per floor),
##          tmp/row_inversion_sens_redlist.csv (long; Red List x floor),
##          tmp/row_inversion_sens_marginals.csv (long; marginal over change x floor),
##          figs/row_inversion_sensitivity.{pdf,png}

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(data.table)
})

DATA <- file.path("..", "Supporting Data 3 (systematic review dataset)- Final Dataset.csv")
SD_FLOOR <- 0.5

## ---- Observed data (identical to script 10) ----
d <- read.csv(DATA, check.names = TRUE, stringsAsFactors = FALSE)
for (col in c("Early.Diversity","Recent.Diversity","Gen.interval","Early.Ne","Recent.Ne"))
  d[[col]] <- suppressWarnings(as.numeric(d[[col]]))
d$obs_pct <- 100 * (d$Recent.Diversity - d$Early.Diversity) / d$Early.Diversity
obs <- d %>%
  filter(is.finite(obs_pct), abs(obs_pct) < 200) %>%
  select(RowID, obs_pct, Gen.interval, Diversity.Type.Group, Red.List.status, Binomen.rotl)

iqr_sd <- function(t) IQR(obs$obs_pct[obs$Gen.interval <= t], na.rm = TRUE) / 1.349

## ---- Sweep: per-row per-cell mean/sd (identical to script 10) ----
sim_files <- list.files("tmp", pattern = "^micro_sweep_Ne.*\\.csv$", full.names = TRUE)
stopifnot(length(sim_files) == 4)
sim <- rbindlist(lapply(sim_files, fread, select = c("RowID","Ne_anc","change_c","pct_change_sim"),
                        colClasses = list(character = "RowID")))
sim <- sim[is.finite(pct_change_sim) & abs(pct_change_sim) < 200]
cell <- as.data.frame(sim[, .(mean_sim = mean(pct_change_sim), sd_sim = sd(pct_change_sim), n_reps = .N),
                          by = .(RowID, Ne_anc, change_c)])
cell$sd_sim <- ifelse(is.na(cell$sd_sim) | cell$n_reps < 2, SD_FLOOR, pmax(cell$sd_sim, SD_FLOOR))

## ---- "net" floor: short-interval observed spread minus SMM sampling spread ----
le1_ids <- obs$RowID[obs$Gen.interval <= 1 & !is.na(obs$Gen.interval)]
sim_le1 <- sim[RowID %in% le1_ids & Ne_anc == 2000 & change_c == 0]
obs_le1_in_sweep <- obs$obs_pct[obs$RowID %in% unique(sim_le1$RowID)]
sd_obs_le1_sweep <- IQR(obs_le1_in_sweep) / 1.349
sd_sim_le1 <- IQR(sim_le1$pct_change_sim) / 1.349
net_sd <- sqrt(max(sd_obs_le1_sweep^2 - sd_sim_le1^2, 0))
cat(sprintf("Net floor: <=1-gen rows in sweep n=%d, obs IQR-SD %.2f, SMM stable (Ne=2000) IQR-SD %.2f -> net %.2f%%\n",
            length(obs_le1_in_sweep), sd_obs_le1_sweep, sd_sim_le1, net_sd))

floors <- data.frame(
  label  = c("0", "4", "8.66", "12", "16", "iqr_le0.5", "iqr_le1", "iqr_le2", "net_le1"),
  tech_sd = c(0, 4, 8.66, 12, 16, iqr_sd(0.5), iqr_sd(1), iqr_sd(2), net_sd),
  stringsAsFactors = FALSE)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) floors <- floors[floors$label %in% strsplit(args[1], ",")[[1]], ]
print(floors)

base <- cell %>% inner_join(obs, by = "RowID")
rl_order <- c("LC","NT","VU","EN","CR")
prior_ge50 <- mean(sort(unique(cell$change_c)) <= -0.5)

summ <- list(); rl_long <- list(); mg_long <- list()
for (k in seq_len(nrow(floors))) {
  lab <- floors$label[k]; ts <- floors$tech_sd[k]
  t0 <- Sys.time()
  post <- base %>%
    mutate(sd_eff = sqrt(sd_sim^2 + ts^2),
           loglik = dnorm(obs_pct, mean = mean_sim, sd = sd_eff, log = TRUE)) %>%
    filter(is.finite(loglik)) %>%
    group_by(RowID) %>%
    mutate(n_cells_i = n(), loglik0 = loglik - max(loglik),
           w = exp(loglik0) / sum(exp(loglik0)),
           entropy = -sum(w * log(w + 1e-300)) / log(n_cells_i)) %>%
    ungroup()

  ## marginal over change only (entropy normalised by log(#change values present))
  mchg <- post %>% group_by(RowID, change_c) %>% summarise(wc = sum(w), .groups = "drop_last") %>%
    summarise(entropy_change = -sum(wc * log(wc + 1e-300)) / log(n()), .groups = "drop")

  rs <- post %>% group_by(RowID) %>%
    summarise(Binomen.rotl = first(Binomen.rotl), Diversity.Type.Group = first(Diversity.Type.Group),
              Red.List.status = first(Red.List.status), Gen.interval = first(Gen.interval),
              obs_pct = first(obs_pct), entropy = first(entropy),
              post_mean_logNe = sum(w * log10(Ne_anc)), post_mean_change = sum(w * change_c),
              map_Ne = Ne_anc[which.max(w)], map_change = change_c[which.max(w)],
              p_decline_ge25 = sum(w[change_c <= -0.25]), p_decline_ge50 = sum(w[change_c <= -0.5]),
              p_growth = sum(w[change_c > 0]), .groups = "drop") %>%
    left_join(mchg, by = "RowID") %>% mutate(tech_sd = ts)
  write.csv(rs, sprintf("tmp/row_inversion_sens_%s.csv", lab), row.names = FALSE)

  n_rows <- n_distinct(post$RowID)
  mg <- post %>% group_by(change_c) %>% summarise(mass = sum(w) / n_rows, .groups = "drop") %>%
    mutate(decline_pct = -100 * change_c, label = lab, tech_sd = ts)
  mN <- post %>% group_by(Ne_anc) %>% summarise(mass = sum(w) / n_rows, .groups = "drop")
  mg_long[[k]] <- mg

  rl <- rs %>% filter(Red.List.status %in% rl_order) %>%
    mutate(rl = factor(Red.List.status, levels = rl_order))
  rlt <- rl %>% group_by(rl) %>% summarise(n = n(), mean_p_decline_ge50 = mean(p_decline_ge50),
                                           mean_p_decline_ge25 = mean(p_decline_ge25),
                                           mean_post_change = mean(post_mean_change),
                                           median_obs_pct = median(obs_pct), .groups = "drop") %>%
    mutate(label = lab, tech_sd = ts)
  rl_long[[k]] <- rlt
  ct  <- suppressWarnings(cor.test(as.integer(rl$rl), rl$p_decline_ge50, method = "spearman"))
  kw  <- kruskal.test(p_decline_ge50 ~ rl, data = rl)
  ## species-level (collapse rows to species means) to reduce pseudo-replication
  sp  <- rl %>% group_by(Binomen.rotl) %>% summarise(rl = first(rl), p = mean(p_decline_ge50), .groups = "drop")
  cts <- suppressWarnings(cor.test(as.integer(sp$rl), sp$p, method = "spearman"))

  summ[[k]] <- data.frame(
    label = lab, tech_sd = round(ts, 3), n_rows = n_rows,
    median_entropy = median(rs$entropy), frac_entropy_gt0.9 = mean(rs$entropy > 0.9),
    median_entropy_change = median(rs$entropy_change),
    frac_entropy_change_gt0.9 = mean(rs$entropy_change > 0.9),
    frac_entropy_change_lt0.5 = mean(rs$entropy_change < 0.5),
    frac_confident_ge50 = mean(rs$p_decline_ge50 > 0.9),
    frac_confident_lt50 = mean(rs$p_decline_ge50 < 0.1),
    mean_p_decline_ge50_all = mean(rs$p_decline_ge50), prior_p_decline_ge50 = prior_ge50,
    pooled_mass_growth50 = mg$mass[mg$change_c == 0.5], pooled_mass_stable = mg$mass[mg$change_c == 0],
    pooled_mass_d25 = mg$mass[mg$change_c == -0.25], pooled_mass_d50 = mg$mass[mg$change_c == -0.5],
    pooled_mass_d75 = mg$mass[mg$change_c == -0.75], pooled_mass_d90 = mg$mass[mg$change_c == -0.9],
    pooled_mass_d99 = mg$mass[mg$change_c == -0.99],
    pooled_mass_Ne100 = mN$mass[mN$Ne_anc == 100], pooled_mass_Ne10000 = mN$mass[mN$Ne_anc == 10000],
    RL_LC = rlt$mean_p_decline_ge50[rlt$rl == "LC"], RL_NT = rlt$mean_p_decline_ge50[rlt$rl == "NT"],
    RL_VU = rlt$mean_p_decline_ge50[rlt$rl == "VU"], RL_EN = rlt$mean_p_decline_ge50[rlt$rl == "EN"],
    RL_CR = rlt$mean_p_decline_ge50[rlt$rl == "CR"],
    RL_spearman_rows = unname(ct$estimate), RL_spearman_rows_p = ct$p.value,
    RL_kruskal_p = kw$p.value,
    RL_spearman_species = unname(cts$estimate), RL_spearman_species_p = cts$p.value,
    RL_n_species = nrow(sp))
  cat(sprintf("[%s] tech_sd=%.2f done in %.1fs: median entropy %.3f, >0.9 %.1f%%, change-entropy median %.3f\n",
              lab, ts, as.numeric(difftime(Sys.time(), t0, units = "secs")),
              median(rs$entropy), 100*mean(rs$entropy > 0.9), median(rs$entropy_change)))
}

summ <- do.call(rbind, summ)
write.csv(summ, "tmp/row_inversion_sensitivity_summary.csv", row.names = FALSE)
write.csv(do.call(rbind, rl_long), "tmp/row_inversion_sens_redlist.csv", row.names = FALSE)
mgl <- do.call(rbind, mg_long)
write.csv(mgl, "tmp/row_inversion_sens_marginals.csv", row.names = FALSE)
options(width = 250)
print(summ %>% mutate(across(where(is.numeric), ~signif(.x, 3))), row.names = FALSE)

## ---- reproduce check against script 10 outputs at the baseline floor ----
if ("iqr_le1" %in% floors$label && file.exists("tmp/row_posterior_summary.csv")) {
  a <- read.csv("tmp/row_posterior_summary.csv", colClasses = c(RowID = "character"))
  b <- read.csv("tmp/row_inversion_sens_iqr_le1.csv", colClasses = c(RowID = "character"))
  m <- merge(a[, c("RowID","entropy","p_decline_ge50")], b[, c("RowID","entropy","p_decline_ge50")], by = "RowID")
  cat(sprintf("Reproduction check vs script 10: %d/%d rows matched, max |d entropy| = %.2e, max |d p50| = %.2e\n",
              nrow(m), nrow(a), max(abs(m$entropy.x - m$entropy.y)), max(abs(m$p_decline_ge50.x - m$p_decline_ge50.y))))
}

## ---- figure: marginal over decline and Red List P(>=50%) vs floor ----
fl <- summ %>% select(label, tech_sd)
mgl$floor <- factor(sprintf("%.2f", mgl$tech_sd), levels = unique(sprintf("%.2f", sort(unique(summ$tech_sd)))))
mglp <- mgl %>% filter(label %in% c("0", "4", "8.66", "12", "16"))
g1 <- ggplot(mglp, aes(factor(decline_pct), mass, fill = floor)) +
  geom_col(position = "dodge") + geom_hline(yintercept = 1/7, linetype = "dashed") +
  scale_fill_viridis_d(name = "tech_sd (%)") +
  labs(x = "True decline (%) [negative = growth]", y = "Pooled posterior mass",
       title = "Pooled marginal over true decline vs. technical-noise floor") +
  theme_minimal(base_family = "serif")
ggsave("figs/row_inversion_sensitivity.pdf", g1, width = 8, height = 4.5)
ggsave("figs/row_inversion_sensitivity.png", g1, width = 8, height = 4.5, dpi = 200)
cat("Done.\n")
