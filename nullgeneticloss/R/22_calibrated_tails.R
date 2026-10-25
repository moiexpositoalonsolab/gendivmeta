## 22_calibrated_tails.R  (E2, 2026-10-25)
## Calibrated per-row tail test (reviewer C2, audit/C/C2-population-genetics.md Q5) as a reproducible script.
## The per-row design-matched SMM sampling null (11_smm_perrow_null_tails.R -> tmp/smm_perrow_null_quantiles.csv,
## pooled over Ne 100/500/2000/10000, 300 stable draws per row) is joined to the clean pi/He rows
## (../tmp/dfpici_locise.csv: same 916 rows as dfpici.csv) by Shaw RowID via `observation` = row index of the
## Supporting Data 3 table (same mapping as 14_). 901 rows have draws.
## z = (observed % change - null median) / null SD.
## The sampling null has no design/scoring component (two fresh samples of a stable population, same loci and
## sample sizes as the study). The <= 1-generation stratum, where no demographic change is expected, calibrates
## that missing component: k = robust SD (1.4826 x MAD) of z in that stratum. Calibrated tails keep each row's
## null shape and widen it by k:   below  = obs < q50 + k (q05 - q50);   above = obs > q50 + k (q95 - q50).
## Inference clusters on PaperID (paper bootstrap, B resamples of papers with replacement):
##   (i) CI of k; (ii) per stratum, CI and P of (share below - share above), with k fixed at its point estimate
##   and with k re-estimated inside every resample; (iii) CIs of each share. Naive binomial / Wilcoxon P values
##   are kept for comparison. Sensitivity: tails at the bootstrap CI bounds of k and at the IQR-based k.
## Outputs (new files, nullgeneticloss/tmp/): calibrated_tails.csv (per row), calibrated_tails_by_stratum.csv,
##   calibrated_tails_k.csv.   Run from nullgeneticloss/ root:  Rscript R/22_calibrated_tails.R
suppressPackageStartupMessages({ library(dplyr) })
set.seed(20261024); B <- 4000
DATA <- file.path("..", "Supporting Data 3 (systematic review dataset)- Final Dataset.csv")
d <- read.csv(DATA, check.names = TRUE, stringsAsFactors = FALSE); d$observation <- seq_len(nrow(d)); d$RowID <- as.character(d$RowID)
ci <- read.csv(file.path("..", "tmp", "dfpici_locise.csv"), check.names = TRUE, stringsAsFactors = FALSE)
x <- d[ci$observation, ]
stopifnot(all(x$PaperID == ci$PaperID), all(x$Binomen.rotl == ci$Binomen.rotl), all(abs(x$Early.Diversity - ci$Early.Diversity) < 1e-9))
ci$RowID <- x$RowID; ci$Diversity.Type <- x$Diversity.Type; ci$Marker.Type.Grouped <- x$Marker.Type.Grouped
ci$Year.Midpoint <- suppressWarnings(as.numeric(x$Year.Midpoint))
q <- read.csv("tmp/smm_perrow_null_quantiles.csv", stringsAsFactors = FALSE); q$RowID <- as.character(q$RowID)
m <- ci %>% select(observation, RowID, PaperID, Binomen.rotl, Diversity.Type, Marker.Type.Grouped, Gen.interval, Year.Midpoint,
                   Percent.Change, SE.Percent.Change, SE.Percent.Change.individuals, pvalue_color) %>%
  inner_join(q %>% select(RowID, q05, q50, q95, sd_null, iqr_null, n_draws), by = "RowID")
cat(sprintf("dfpici rows %d; with SMM null %d; Gen.interval missing %d\n", nrow(ci), nrow(m), sum(!is.finite(m$Gen.interval))))
m <- m %>% filter(is.finite(Percent.Change), is.finite(Gen.interval), is.finite(sd_null), sd_null > 0)
m$z <- (m$Percent.Change - m$q50) / m$sd_null
m$stratum <- as.character(cut(m$Gen.interval, c(-Inf, 1, 10, Inf), labels = c("le1", "gt1_le10", "gt10")))
rsd <- function(z) 1.4826 * mad(z, constant = 1)
k_hat <- rsd(m$z[m$stratum == "le1"]); k_iqr <- IQR(m$z[m$stratum == "le1"]) / 1.349
tails <- function(s, k) c(lo = mean(s$Percent.Change < s$q50 + k * (s$q05 - s$q50)), hi = mean(s$Percent.Change > s$q50 + k * (s$q95 - s$q50)))
STRATA <- c("le1", "gt1_le10", "gt10", "gt1", "all")
sel <- function(df, nm) switch(nm, le1 = df[df$stratum == "le1", ], gt1_le10 = df[df$stratum == "gt1_le10", ], gt10 = df[df$stratum == "gt10", ],
                              gt1 = df[df$Gen.interval > 1, ], all = df)
## per-row flags at the point estimate of k
m$below5_raw <- m$Percent.Change < m$q05; m$above95_raw <- m$Percent.Change > m$q95
m$below5_cal <- m$Percent.Change < m$q50 + k_hat * (m$q05 - m$q50); m$above95_cal <- m$Percent.Change > m$q50 + k_hat * (m$q95 - m$q50)
m$k_used <- k_hat
write.csv(m, "tmp/calibrated_tails.csv", row.names = FALSE)

## ---------------------------------------------------------------- paper bootstrap
papers <- split(seq_len(nrow(m)), m$PaperID); P <- length(papers)
one_boot <- function() {
  idx <- unlist(papers[sample.int(P, P, replace = TRUE)], use.names = FALSE); mb <- m[idx, ]
  kb <- rsd(mb$z[mb$stratum == "le1"])
  out <- unlist(lapply(STRATA, function(nm) { s <- sel(mb, nm)
    c(tails(s, k_hat), tails(s, kb), tails(s, 1), n = nrow(s)) }))
  c(out, kb = kb) }
bt <- replicate(B, one_boot())                       # (5 strata x 7 + 1) x B
rn <- c(outer(c("lo_kfix", "hi_kfix", "lo_kre", "hi_kre", "lo_raw", "hi_raw", "n"), STRATA, function(a, b) paste(b, a, sep = "."))); rownames(bt) <- c(rn, "kb")
k_ci <- quantile(bt["kb", ], c(.025, .975))
cat(sprintf("\nk (robust SD of z, <= 1 generation): %.3f  [paper-bootstrap 95%% CI %.3f, %.3f]; IQR-based %.3f; B = %d; papers %d\n", k_hat, k_ci[1], k_ci[2], k_iqr, B, P))
pboot <- function(v) 2 * min(mean(v <= 0), mean(v >= 0))   # two-sided percentile-bootstrap P for a difference
rows <- lapply(STRATA, function(nm) { s <- sel(m, nm)
  raw <- tails(s, 1); cal <- tails(s, k_hat); lo_k <- tails(s, k_ci[1]); hi_k <- tails(s, k_ci[2]); iq <- tails(s, k_iqr)
  nlo <- sum(s$Percent.Change < s$q50 + k_hat * (s$q05 - s$q50)); nhi <- sum(s$Percent.Change > s$q50 + k_hat * (s$q95 - s$q50))
  d_fix <- bt[paste0(nm, ".lo_kfix"), ] - bt[paste0(nm, ".hi_kfix"), ]; d_re <- bt[paste0(nm, ".lo_kre"), ] - bt[paste0(nm, ".hi_kre"), ]
  d_raw <- bt[paste0(nm, ".lo_raw"), ] - bt[paste0(nm, ".hi_raw"), ]
  lo_re <- bt[paste0(nm, ".lo_kre"), ]; hi_re <- bt[paste0(nm, ".hi_kre"), ]
  data.frame(stratum = nm, n = nrow(s), n_papers = n_distinct(s$PaperID), n_species = n_distinct(s$Binomen.rotl),
             robust_sd_z = rsd(s$z), median_z = median(s$z), wilcoxon_p_naive = wilcox.test(s$z)$p.value,
             share_negative = mean(s$Percent.Change < 0), binom_p_negative_naive = binom.test(sum(s$Percent.Change < 0), nrow(s))$p.value,
             raw_below5 = raw["lo"], raw_above95 = raw["hi"], raw_n_below = sum(s$below5_raw), raw_n_above = sum(s$above95_raw),
             raw_binom_p_naive = binom.test(sum(s$below5_raw), sum(s$below5_raw) + sum(s$above95_raw))$p.value,
             raw_diff_boot_p = pboot(d_raw), raw_diff_boot_lo = quantile(d_raw, .025), raw_diff_boot_hi = quantile(d_raw, .975),
             k = k_hat, cal_below5 = cal["lo"], cal_above95 = cal["hi"], cal_n_below = nlo, cal_n_above = nhi, cal_diff = cal["lo"] - cal["hi"],
             cal_binom_p_naive = if (nlo + nhi > 0) binom.test(nlo, nlo + nhi)$p.value else NA,
             cal_diff_boot_p_kfix = pboot(d_fix), cal_diff_boot_lo_kfix = quantile(d_fix, .025), cal_diff_boot_hi_kfix = quantile(d_fix, .975),
             cal_diff_boot_p_kre = pboot(d_re), cal_diff_boot_lo_kre = quantile(d_re, .025), cal_diff_boot_hi_kre = quantile(d_re, .975),
             cal_diff_wald_p_kre = 2 * pnorm(-abs((cal["lo"] - cal["hi"]) / sd(d_re))),
             cal_below5_boot_lo_kre = quantile(lo_re, .025), cal_below5_boot_hi_kre = quantile(lo_re, .975),
             cal_above95_boot_lo_kre = quantile(hi_re, .025), cal_above95_boot_hi_kre = quantile(hi_re, .975),
             cal_below5_at_k_lo = lo_k["lo"], cal_above95_at_k_lo = lo_k["hi"], cal_below5_at_k_hi = hi_k["lo"], cal_above95_at_k_hi = hi_k["hi"],
             cal_below5_at_k_iqr = iq["lo"], cal_above95_at_k_iqr = iq["hi"],
             median_null_sd = median(s$sd_null), median_obs_pct = median(s$Percent.Change), median_se_loci = median(s$SE.Percent.Change, na.rm = TRUE),
             median_se_individuals = median(s$SE.Percent.Change.individuals, na.rm = TRUE), row.names = NULL) })
res <- bind_rows(rows)
write.csv(res, "tmp/calibrated_tails_by_stratum.csv", row.names = FALSE)
mk <- m %>% group_by(Marker.Type.Grouped) %>% summarise(n = n(), robust_sd_z = rsd(z), raw_below5 = mean(below5_raw), raw_above95 = mean(above95_raw),
                                                        cal_below5 = mean(below5_cal), cal_above95 = mean(above95_cal), .groups = "drop") %>% arrange(desc(n))
kfile <- data.frame(quantity = c("k_hat_robustSD_le1", "k_ci_lo", "k_ci_hi", "k_iqr_le1", "B", "n_papers", "n_rows", "n_rows_le1",
                                 "robust_sd_z_all", "excess_sd_pct_median_row"),
                    value = c(k_hat, k_ci, k_iqr, B, P, nrow(m), sum(m$stratum == "le1"), rsd(m$z), sqrt(max(k_hat^2 - 1, 0)) * median(m$sd_null[m$stratum == "le1"])))
write.csv(kfile, "tmp/calibrated_tails_k.csv", row.names = FALSE); write.csv(mk, "tmp/calibrated_tails_by_marker.csv", row.names = FALSE)
cat("\n--- per stratum (shares; P = paper-bootstrap two-sided P for share below - share above) ---\n")
print(res %>% transmute(stratum, n, n_papers, robust_sd_z = round(robust_sd_z, 2), raw = sprintf("%.1f%% / %.1f%%", 100 * raw_below5, 100 * raw_above95),
                        raw_P_boot = signif(raw_diff_boot_p, 2), cal = sprintf("%.1f%% / %.1f%%", 100 * cal_below5, 100 * cal_above95),
                        cal_n = sprintf("%d vs %d", cal_n_below, cal_n_above), P_binom = signif(cal_binom_p_naive, 2), P_boot_kfix = signif(cal_diff_boot_p_kfix, 2),
                        P_boot_kre = signif(cal_diff_boot_p_kre, 2), P_wald_kre = signif(cal_diff_wald_p_kre, 2),
                        diff_CI_kre = sprintf("[%.1f, %.1f]", 100 * cal_diff_boot_lo_kre, 100 * cal_diff_boot_hi_kre),
                        below_CI = sprintf("[%.1f, %.1f]", 100 * cal_below5_boot_lo_kre, 100 * cal_below5_boot_hi_kre),
                        above_CI = sprintf("[%.1f, %.1f]", 100 * cal_above95_boot_lo_kre, 100 * cal_above95_boot_hi_kre),
                        at_k_lo = sprintf("%.1f/%.1f", 100 * cal_below5_at_k_lo, 100 * cal_above95_at_k_lo), at_k_hi = sprintf("%.1f/%.1f", 100 * cal_below5_at_k_hi, 100 * cal_above95_at_k_hi),
                        med_z = round(median_z, 2), wilcox_P = signif(wilcoxon_p_naive, 2), neg = sprintf("%.1f%%", 100 * share_negative)) %>% as.data.frame(), row.names = FALSE)
cat("\n--- by marker ---\n"); print(as.data.frame(mk %>% mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)
cat("\nWrote tmp/calibrated_tails.csv, tmp/calibrated_tails_by_stratum.csv, tmp/calibrated_tails_k.csv, tmp/calibrated_tails_by_marker.csv\n")
