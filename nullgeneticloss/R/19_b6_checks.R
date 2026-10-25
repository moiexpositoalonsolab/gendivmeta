## 19_b6_checks.R — premise-audit checks for the matched simulation and nulls (auditor B6, 2026-10-25)
## Run from nullgeneticloss/:  Rscript R/19_b6_checks.R   → tmp/b6_*.csv
suppressPackageStartupMessages({library(data.table); library(dplyr)})
dir.create("tmp", showWarnings = FALSE)
out <- list()
num <- function(x) suppressWarnings(as.numeric(x))

## ---- A. Regression to the mean / calibration dependence -------------------------------------
dfp <- fread("../tmp/dfpici.csv")
dfp[, Early.Diversity := num(Early.Diversity)]
ok <- is.finite(dfp$Percent.Change) & abs(dfp$Percent.Change) < 200 & is.finite(dfp$Early.Diversity)
rtm_obs <- data.table(
  set = "observed clean pi/He (|%|<200)", n = sum(ok),
  spearman_pct_vs_early = cor(dfp$Percent.Change[ok], dfp$Early.Diversity[ok], method = "spearman"),
  pearson_pct_vs_early  = cor(dfp$Percent.Change[ok], dfp$Early.Diversity[ok]),
  slope_pct_per_0.1He   = coef(lm(Percent.Change ~ Early.Diversity, data = dfp[ok]))[2] / 10)
## He-only rows if a metric column exists
if ("Diversity.Type" %in% names(dfp)) {
  okh <- ok & dfp$Diversity.Type == "He"
  rtm_obs <- rbind(rtm_obs, data.table(set = "observed clean He rows only", n = sum(okh),
    spearman_pct_vs_early = cor(dfp$Percent.Change[okh], dfp$Early.Diversity[okh], method = "spearman"),
    pearson_pct_vs_early  = cor(dfp$Percent.Change[okh], dfp$Early.Diversity[okh]),
    slope_pct_per_0.1He   = coef(lm(Percent.Change ~ Early.Diversity, data = dfp[okh]))[2] / 10))
}
## simulated stable cells (sweep, change_c == 0): correlation of simulated % change with the calibration target
sim_rtm <- rbindlist(lapply(c(100, 500, 2000, 10000), function(ne) {
  s <- fread(sprintf("tmp/micro_sweep_Ne%d.csv", ne), select = c("RowID","change_c","He_early_target","He_early_sim","He_recent_sim","pct_change_sim"))
  s <- s[change_c == 0 & is.finite(pct_change_sim) & abs(pct_change_sim) < 200]
  data.table(set = sprintf("simulated stable, Ne=%d", ne), n = nrow(s),
             spearman_pct_vs_early = cor(s$pct_change_sim, s$He_early_target, method = "spearman"),
             pearson_pct_vs_early  = cor(s$pct_change_sim, s$He_early_target),
             slope_pct_per_0.1He   = coef(lm(pct_change_sim ~ He_early_target, data = s))[2] / 10,
             mean_pct = mean(s$pct_change_sim),
             mean_pct_He_below_0.5 = mean(s$pct_change_sim[s$He_early_target < 0.5]),
             mean_pct_He_above_0.8 = mean(s$pct_change_sim[s$He_early_target > 0.8]),
             ## calibration accuracy: realized mean early He vs target, by He bin
             calib_bias_low  = mean((s$He_early_sim - s$He_early_target)[s$He_early_target < 0.5]),
             calib_bias_high = mean((s$He_early_sim - s$He_early_target)[s$He_early_target > 0.8]))
}))
out$A_rtm <- rbindlist(list(rtm_obs, sim_rtm), fill = TRUE)
fwrite(out$A_rtm, "tmp/b6_regression_to_mean.csv")

## ---- B. Per-Ne tail exceedance (does pooling across Ne hide Ne-dependence?) -------------------
q <- fread("tmp/smm_perrow_null_quantiles.csv")
## join observed % change by row key (quantile file RowID = Shaw CSV RowID or observation index; try both)
d <- fread("../Supporting Data 3 (systematic review dataset)- Final Dataset.csv", select = c("RowID","Early.Diversity","Recent.Diversity","Gen.interval","Diversity.Type"))
d[, obs_pct := 100 * (num(Recent.Diversity) - num(Early.Diversity)) / num(Early.Diversity)]
d[, idx := as.character(.I)]
q[, RowID := as.character(RowID)]
m <- merge(q, d[, .(RowID, obs_pct, Gen.interval, Diversity.Type)], by = "RowID")
key_used <- "RowID"
if (nrow(m) < 100) { m <- merge(q, d[, .(RowID = idx, obs_pct, Gen.interval, Diversity.Type)], by = "RowID"); key_used <- "row index" }
m <- m[is.finite(obs_pct) & abs(obs_pct) < 200]
## restrict to He rows if the pooled analysis did (compare counts)
tail_tab <- rbindlist(lapply(c("pooled","Ne100","Ne500","Ne2000","Ne10000"), function(k) {
  lo <- if (k == "pooled") m$q05 else m[[paste0("q05_", k)]]
  hi <- if (k == "pooled") m$q95 else m[[paste0("q95_", k)]]
  data.table(null = k, n = nrow(m), below_5pct = mean(m$obs_pct < lo), above_95pct = mean(m$obs_pct > hi),
             below_le1gen = mean(m$obs_pct[m$Gen.interval <= 1] < lo[m$Gen.interval <= 1]),
             above_le1gen = mean(m$obs_pct[m$Gen.interval <= 1] > hi[m$Gen.interval <= 1]),
             below_gt10gen = mean(m$obs_pct[m$Gen.interval > 10] < lo[m$Gen.interval > 10]),
             above_gt10gen = mean(m$obs_pct[m$Gen.interval > 10] > hi[m$Gen.interval > 10]),
             median_halfwidth = median((hi - lo) / 2))
}))
tail_tab[, join_key := key_used]
out$B_tails <- tail_tab
fwrite(tail_tab, "tmp/b6_tails_by_Ne.csv")

## ---- C. Iso-line interpolation sensitivity -----------------------------------------------
cross <- function(x, y, ref) { # x = decline fraction (0..0.99), y = recovered (decreasing); linear interpolation
  o <- order(x); x <- x[o]; y <- y[o]
  i <- which(y[-1] <= ref & y[-length(y)] > ref)
  if (length(i) == 0) return(NA_real_); i <- i[1]
  x[i] + (y[i] - ref) / (y[i] - y[i+1]) * (x[i+1] - x[i])
}
iso <- rbindlist(lapply(list(
  list(name = "trimmed-mean % (2,299 rows) vs -1.40", f = "tmp/micro_meta_summary_v2.csv", col = "pct_trim_mean", ref = -1.40),
  list(name = "weighted g v3 (2,299 rows) vs -0.048", f = "tmp/micro_meta_summary_v3.csv", col = "g_w_mean", ref = -0.048),
  list(name = "MCMC % clean 901 rows vs -1.40", f = "tmp/mcmc_isoline_clean_v2.csv", col = "pct_intercept_mean", ref = -1.40)
), function(sp) {
  s <- fread(sp$f); if (!"change_c" %in% names(s)) return(NULL)
  s <- s[change_c <= 0]
  s[, decline := -change_c]
  rbindlist(lapply(unique(s$Ne_anc), function(ne) {
    z <- s[Ne_anc == ne]
    lin  <- cross(z$decline, z[[sp$col]], sp$ref)
    ## interpolate on log(N0/N1) = -log(1 - decline)
    xl   <- -log(1 - pmin(z$decline, 0.99)); cl <- cross(xl, z[[sp$col]], sp$ref); logN <- if (is.na(cl)) NA else 1 - exp(-cl)
    ## interpolate on log(decline) (excluding 0)
    zz <- z[decline > 0]; xd <- log(zz$decline); cd <- cross(xd, zz[[sp$col]], sp$ref); logD <- if (is.na(cd)) NA else exp(cd)
    data.table(reference = sp$name, Ne = ne, linear = round(100*lin,1), on_logN0N1 = round(100*logN,1), on_logdecline = round(100*logD,1),
               value_at_90 = z[[sp$col]][z$decline == 0.9], value_at_99 = z[[sp$col]][z$decline == 0.99])
  }))
}))
out$C_iso <- iso
fwrite(iso, "tmp/b6_isoline_interpolation.csv")

## ---- D. Mixture linearity in f (rule A) ---------------------------------------------------
mx <- fread("tmp/mixture_scenarios_v2.csv")
mxA <- mx[rule == "A_random" & collapse == -0.9]
lin_tab <- mxA[, {
  full <- pct_mcmc_mean[which.max(f)]
  .(f = f, recovered = round(pct_mcmc_mean, 3), linear_prediction = round(f / max(f) * full, 3), ratio = round(pct_mcmc_mean / (f / max(f) * full), 2))
}, by = Ne_anc]
out$D_mix <- lin_tab
fwrite(lin_tab, "tmp/b6_mixture_linearity.csv")

## ---- E. Distinguishability overlaps per scale ------------------------------------------------
ov <- function(f, lo, hi) {
  s <- fread(f); s <- s[change_c <= 0]; s[, decline := -change_c]
  rbindlist(lapply(unique(s$Ne_anc), function(ne) {
    z <- s[Ne_anc == ne]; st <- z[decline == 0]
    z[, overlaps_stable := (get(hi) >= st[[lo]]) & (get(lo) <= st[[hi]])]
    data.table(Ne = ne, largest_decline_overlapping = max(z$decline[z$overlaps_stable]), smallest_decline_separating = suppressWarnings(min(z$decline[!z$overlaps_stable & z$decline > 0])))
  }))
}
dist <- rbind(cbind(scale = "weighted g (v3)", ov("tmp/micro_meta_summary_v3.csv", "g_w_p025", "g_w_p975")),
              cbind(scale = "trimmed % (v2)",  ov("tmp/micro_meta_summary_v2.csv", "pct_trim_p025", "pct_trim_p975")),
              cbind(scale = "MCMC % clean 901", ov("tmp/mcmc_isoline_clean_v2.csv", "pct_lo", "pct_hi")))
out$E_dist <- dist
fwrite(dist, "tmp/b6_distinguishability.csv")

## ---- F. MCMC stable null: distance of the observed and width -----------------------------------
mc <- fread("tmp/mcmc_isoline_clean_v2.csv")[change_c == 0]
mcz <- mc[, .(Ne_anc, n_fits, pct_mean = pct_intercept_mean, pct_lo, pct_hi, pct_sd = pct_intercept_sd,
              z_obs_1.40 = (-1.40 - pct_intercept_mean) / pct_intercept_sd, z_obs_1.32 = (-1.32 - pct_intercept_mean) / pct_intercept_sd)]
out$F_mcmc <- mcz
fwrite(mcz, "tmp/b6_mcmc_null_distance.csv")

## ---- G. Technical-noise widening (independent per-row noise; analytic) -------------------------
## robust per-row SDs from IQR/1.349: observed 11.9 (Table S26), simulated 4.1-5.3; technical = sqrt(obs^2 - sim^2)
sd_obs <- 11.9/1.349; sd_sim <- c(5.3, 4.4, 4.2, 4.1)/1.349
tech <- sqrt(pmax(sd_obs^2 - sd_sim^2, 0))
widen <- data.table(Ne = c(100,500,2000,10000), sd_obs_robust = sd_obs, sd_sim_robust = sd_sim, sd_tech_per_row = tech,
                    null_halfwidth_pct_sampling_only = 1.96 * mcz$pct_sd[match(c(100,500,2000,10000), mcz$Ne_anc)],
                    added_sd_pooled_901_independent = tech / sqrt(901))
widen[, null_halfwidth_with_indep_tech := sqrt(null_halfwidth_pct_sampling_only^2 + (1.96*added_sd_pooled_901_independent)^2)]
## paper-level correlated shifts: 385 papers in the clean subset; if a fraction of the technical SD is shared within paper
widen[, added_sd_if_fully_paper_level := tech / sqrt(385)]
widen[, null_halfwidth_if_paper_level := sqrt(null_halfwidth_pct_sampling_only^2 + (1.96*added_sd_if_fully_paper_level)^2)]
out$G_widen <- widen
fwrite(widen, "tmp/b6_technical_noise_widening.csv")

## ---- H. Self-consistent Ne from SMM equilibrium He ---------------------------------------------
He <- c(0.5, 0.6, 0.7, 0.8, 0.9); mu <- c(1e-4, 5e-4, 1e-3, 5e-3)
grid <- CJ(He = He, mu = mu); grid[, Ne := ((1/(1-He))^2 - 1) / (8*mu)]
out$H_Ne <- dcast(grid, He ~ mu, value.var = "Ne")
fwrite(out$H_Ne, "tmp/b6_selfconsistent_Ne.csv")

for (n in names(out)) { cat("\n====", n, "====\n"); print(out[[n]], digits = 3) }
