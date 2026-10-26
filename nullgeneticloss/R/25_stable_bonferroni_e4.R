## 25_stable_bonferroni_e4.R  (E4, 2026-10-25)
## How many Bonferroni-significant declines / increases does a replicate meta-analysis produce when every population
## is stable? Uses the per-row design-matched SMM stable draws of 11_smm_perrow_null_tails.R. No per-draw file was
## written by that pipeline (tmp/smm_perrow_null_quantiles.csv stores quantiles only), so the draws are re-read from
## the same 8 source files with the same filter (tmp/micro_sweep_Ne{100,500,2000,10000}.csv, change_c == 0, 15 reps;
## tmp/micro_stable_Ne{..}_reps60.csv, 60 reps; finite pct_change_sim) and checked against the stored quantiles.
## Rows: the 901 clean pi/He rows of 22_ (../tmp/dfpici_locise.csv joined by RowID).
## z_sim = simulated % change / SE.Percent.Change (the row's loci-based SE, dfpici_locise.csv); Bonferroni for 916
## tests, two-sided: |z| > qnorm(1 - 0.05 / 916 / 2) = 4.035.
## Replicate meta-analyses: (A, primary) each row's draws randomly permuted (Ne-pooled null, as in 22_), replicate r takes
## the r-th permuted draw of every row (rows with < 300 draws recycle their permutation); 300 replicates.
## (B, sensitivity) Ne-coherent: replicate (Ne, j) takes the j-th draw at that Ne of every row; 75 replicates per Ne.
## (C, extra) scheme A widened by the calibration factor k of 22_ (draw -> q50 + k (draw - q50), k = 1.64), i.e. the null that
##   reproduces the spread of the <= 1-generation studies.
## Implied drift N1 for significant simulated declines: N1 = 1 / (2 (1 - (1 - X)^(1/t))), X = -% change / 100, t = Gen.interval.
## Outputs (new, nullgeneticloss/tmp/): e4_stable_bonferroni.csv (summary), e4_stable_bonferroni_reps.csv (per replicate),
##   e4_stable_bonferroni_perrow.csv (per row: how often significant under the stable null).
## Run from nullgeneticloss/ root:  Rscript R/25_stable_bonferroni_e4.R
suppressPackageStartupMessages({ library(dplyr); library(data.table) })
t0 <- Sys.time(); set.seed(20261024)
NTEST <- 916; THR <- qnorm(1 - 0.05 / NTEST / 2)
DATA <- file.path("..", "Supporting Data 3 (systematic review dataset)- Final Dataset.csv")
d <- read.csv(DATA, check.names = TRUE, stringsAsFactors = FALSE); d$observation <- seq_len(nrow(d)); d$RowID <- as.character(d$RowID)
ci <- read.csv(file.path("..", "tmp", "dfpici_locise.csv"), check.names = TRUE, stringsAsFactors = FALSE)
x <- d[ci$observation, ]
stopifnot(all(x$PaperID == ci$PaperID), all(x$Binomen.rotl == ci$Binomen.rotl), all(abs(x$Early.Diversity - ci$Early.Diversity) < 1e-9))
ci$RowID <- x$RowID
q <- read.csv("tmp/smm_perrow_null_quantiles.csv", stringsAsFactors = FALSE); q$RowID <- as.character(q$RowID)
m <- ci %>% select(observation, RowID, PaperID, Binomen.rotl, Gen.interval, Percent.Change, SE.Percent.Change, HedgesG, HedgesG.err, Early.Sample.N) %>%
  inner_join(q %>% select(RowID, q05, q50, q95, sd_null, n_draws), by = "RowID") %>%
  filter(is.finite(Percent.Change), is.finite(Gen.interval), is.finite(sd_null), sd_null > 0)
stopifnot(nrow(m) == 901, all(is.finite(m$SE.Percent.Change)), all(m$SE.Percent.Change > 0))

## ---------------------------------------------------------------- re-read the stable draws exactly as 11_ did
sweep_files <- list.files("tmp", pattern = "^micro_sweep_Ne[0-9]+[.]csv$", full.names = TRUE)
extra_files <- list.files("tmp", pattern = "^micro_stable_Ne[0-9]+_reps60[.]csv$", full.names = TRUE)
extra_ok <- extra_files[sapply(extra_files, function(f) {
  lg <- sub("^tmp/micro_stable_(Ne[0-9]+_reps60)[.]csv$", "tmp/log_micro_stable_\\1.txt", f)
  file.exists(lg) && any(grepl("^Wrote", readLines(lg, warn = FALSE))) })]
files <- c(sweep_files, extra_ok); stopifnot(length(files) == 8)
sim <- rbindlist(lapply(seq_along(files), function(i) {
  z <- fread(files[i], select = c("RowID", "Ne_anc", "change_c", "rep", "pct_change_sim"), colClasses = list(character = "RowID"))
  z <- z[change_c == 0]; z[, file_i := i]; z }))
sim <- sim[is.finite(pct_change_sim)]
cat(sprintf("stable draws re-read: %d from %d files; rows %d\n", nrow(sim), length(files), uniqueN(sim$RowID)))
sim <- sim[RowID %in% m$RowID]
chk <- sim[, .(q05 = quantile(pct_change_sim, .05), q50 = median(pct_change_sim), q95 = quantile(pct_change_sim, .95), sd_null = sd(pct_change_sim), n = .N), by = RowID]
chk <- merge(chk, as.data.table(m)[, .(RowID, q05s = q05, q50s = q50, q95s = q95, sds = sd_null, ns = n_draws)], by = "RowID")
dev <- with(chk, max(abs(c(q05 - q05s, q50 - q50s, q95 - q95s, sd_null - sds)))); stopifnot(nrow(chk) == 901, dev < 1e-8, all(chk$n == chk$ns))
cat(sprintf("check vs smm_perrow_null_quantiles.csv: 901 rows, max |deviation| of q05/q50/q95/sd = %.2g; draws/row: %d rows with 300, min %d\n",
            dev, sum(chk$n == 300), min(chk$n)))

## ---------------------------------------------------------------- replicate matrices
R <- 300; ri <- match(m$RowID, unique(m$RowID)); stopifnot(!anyDuplicated(m$RowID))
dl <- split(sim$pct_change_sim, factor(sim$RowID, levels = m$RowID))           # file order, as in 11_
S_A <- t(vapply(dl, function(v) { p <- v[sample.int(length(v))]; p[((seq_len(R) - 1) %% length(p)) + 1] }, numeric(R)))   # 901 x 300
NEs <- sort(unique(sim$Ne_anc)); J <- 75
S_B <- do.call(cbind, lapply(NEs, function(ne) { s <- sim[Ne_anc == ne]; setorder(s, file_i, rep)
  l <- split(s$pct_change_sim, factor(s$RowID, levels = m$RowID))
  t(vapply(l, function(v) if (length(v) == 0) rep(NA_real_, J) else v[((seq_len(J) - 1) %% length(v)) + 1], numeric(J))) }))   # 901 x (4 x 75)
neB <- rep(NEs, each = J)
se <- m$SE.Percent.Change; g3 <- as.character(cut(m$Gen.interval, c(-Inf, 1, 10, Inf), labels = c("le1", "gt1_le10", "gt10")))
N1 <- function(pct, t) { X <- -pct / 100; r <- ifelse(X >= 1, 0, (1 - pmin(X, 1))^(1 / t)); 1 / (2 * (1 - r)) }
count_reps <- function(S) { Z <- S / se; dec <- Z < -THR; inc <- Z > THR; dec[is.na(dec)] <- FALSE; inc[is.na(inc)] <- FALSE
  list(dec = colSums(dec), inc = colSums(inc), dec_le1 = colSums(dec[g3 == "le1", , drop = FALSE]), dec_gt1_le10 = colSums(dec[g3 == "gt1_le10", , drop = FALSE]),
       dec_gt10 = colSums(dec[g3 == "gt10", , drop = FALSE]), decM = dec, incM = inc) }
cA <- count_reps(S_A); cB <- count_reps(S_B)
kf <- read.csv("tmp/calibrated_tails_k.csv"); k_hat <- kf$value[kf$quantity == "k_hat_robustSD_le1"]; stopifnot(round(k_hat, 2) == 1.64)
S_C <- m$q50 + k_hat * (S_A - m$q50); cC <- count_reps(S_C)

## ---------------------------------------------------------------- observed comparators (same threshold)
zl <- ci$Percent.Change / ci$SE.Percent.Change; zg <- ci$HedgesG / sqrt(ci$HedgesG.err); in901 <- ci$RowID %in% m$RowID
obs <- c(lociSE_916_dec = sum(zl < -THR, na.rm = TRUE), lociSE_916_inc = sum(zl > THR, na.rm = TRUE),
         lociSE_901_dec = sum(zl[in901] < -THR, na.rm = TRUE), lociSE_901_inc = sum(zl[in901] > THR, na.rm = TRUE),
         g_916_dec = sum(zg < -THR, na.rm = TRUE), g_916_inc = sum(zg > THR, na.rm = TRUE),
         g_901_dec = sum(zg[in901] < -THR, na.rm = TRUE), g_901_inc = sum(zg[in901] > THR, na.rm = TRUE))
if (!(obs[["lociSE_916_dec"]] == 18 && obs[["lociSE_916_inc"]] == 14)) message("NOTE (E6): reported-error Bonferroni counts now ", obs[["lociSE_916_dec"]], "/", obs[["lociSE_916_inc"]], " (E4 had 18/14; rows with an undefined per-locus SE are excluded)"); stopifnot(obs[["g_916_dec"]] == 14, obs[["g_916_inc"]] == 11)
N1_obs_l <- N1(ci$Percent.Change[which(zl < -THR)], ci$Gen.interval[which(zl < -THR)])
N1_obs_g <- N1(ci$Percent.Change[which(zg < -THR)], ci$Gen.interval[which(zg < -THR)])

## ---------------------------------------------------------------- summaries
qs <- function(v, type = 7) c(median = median(v), lo95 = quantile(v, .025, names = FALSE, type = type), hi95 = quantile(v, .975, names = FALSE, type = type), mean = mean(v), min = min(v), max = max(v))
pemp <- function(v, o) (1 + sum(v >= o)) / (1 + length(v))
mk <- function(scheme, ne, cc, sel) bind_rows(lapply(c("dec", "inc", "dec_le1", "dec_gt1_le10", "dec_gt10"), function(nm) { v <- cc[[nm]][sel]
  o_l <- if (nm == "dec") obs[["lociSE_901_dec"]] else if (nm == "inc") obs[["lociSE_901_inc"]] else NA
  o_g <- if (nm == "dec") obs[["g_901_dec"]] else if (nm == "inc") obs[["g_901_inc"]] else NA
  data.frame(scheme = scheme, Ne = ne, n_reps = length(v), quantity = c(dec = "sig_declines", inc = "sig_increases", dec_le1 = "sig_declines_le1gen",
             dec_gt1_le10 = "sig_declines_1to10gen", dec_gt10 = "sig_declines_gt10gen")[[nm]], t(qs(v, type = 1)),
             share_reps_ge1 = mean(v >= 1), obs_lociSE_901 = o_l, p_emp_ge_obs_lociSE_901 = if (is.na(o_l)) NA else pemp(v, o_l),
             obs_g_901 = o_g, p_emp_ge_obs_g_901 = if (is.na(o_g)) NA else pemp(v, o_g), row.names = NULL) }))
summ <- bind_rows(mk("A_pooled_random", "pooled", cA, seq_len(R)), mk("B_Ne_coherent", "all", cB, seq_along(neB)),
                  bind_rows(lapply(NEs, function(ne) mk("B_Ne_coherent", as.character(ne), cB, which(neB == ne)))), mk("C_calibrated_k", "pooled", cC, seq_len(R)))
## N1 of significant simulated declines (scheme A, pooled over replicates) vs observed
wA <- which(cA$decM, arr.ind = TRUE); n1A <- N1(S_A[wA], m$Gen.interval[wA[, 1]])
per_rep_med <- tapply(n1A, wA[, 2], median)
wB <- which(cB$decM, arr.ind = TRUE); n1B <- N1(S_B[wB], m$Gen.interval[wB[, 1]])
wC <- which(cC$decM, arr.ind = TRUE); n1C <- N1(S_C[wC], m$Gen.interval[wC[, 1]])
n1B_ne <- lapply(NEs, function(ne) n1B[neB[wB[, 2]] == ne]); eB_ne <- lapply(NEs, function(ne) m$Early.Sample.N[wB[neB[wB[, 2]] == ne, 1]])
n1rows <- data.frame(scheme = c("A_pooled_random", "A_pooled_random", "B_Ne_coherent", rep("B_Ne_coherent", length(NEs)), "C_calibrated_k", "observed_lociSE_916", "observed_g_916"),
                     Ne = c("pooled", "pooled", "all", as.character(NEs), "pooled", "-", "-"), n_reps = c(R, length(per_rep_med), ncol(S_B), rep(J, length(NEs)), R, NA, NA),
                     quantity = c("N1_sig_sim_declines_pooled", "N1_median_per_replicate", "N1_sig_sim_declines_pooled", rep("N1_sig_sim_declines_pooled", length(NEs)),
                                  "N1_sig_sim_declines_pooled", "N1_sig_obs_declines", "N1_sig_obs_declines"),
                     rbind(qs(n1A), qs(per_rep_med), qs(n1B), do.call(rbind, lapply(n1B_ne, qs)), qs(n1C), qs(N1_obs_l), qs(N1_obs_g)), share_reps_ge1 = NA,
                     obs_lociSE_901 = NA, p_emp_ge_obs_lociSE_901 = NA, obs_g_901 = NA, p_emp_ge_obs_g_901 = NA, row.names = NULL)
n1rows$n_values <- c(length(n1A), length(per_rep_med), length(n1B), lengths(n1B_ne), length(n1C), length(N1_obs_l), length(N1_obs_g)); summ$n_values <- NA
n1rows$share_N1_lt_EarlySampleN <- c(mean(n1A < m$Early.Sample.N[wA[, 1]]), NA, mean(n1B < m$Early.Sample.N[wB[, 1]]), mapply(function(a, b) mean(a < b), n1B_ne, eB_ne),
  mean(n1C < m$Early.Sample.N[wC[, 1]]),
  mean(N1_obs_l < ci$Early.Sample.N[which(zl < -THR)]), mean(N1_obs_g < ci$Early.Sample.N[which(zg < -THR)])); summ$share_N1_lt_EarlySampleN <- NA
summ <- bind_rows(summ, n1rows)
summ$threshold_abs_z <- THR; summ$n_tests_bonferroni <- NTEST; summ$n_rows_simulated <- nrow(m)
summ$obs_lociSE_916 <- ifelse(summ$quantity == "sig_declines", obs[["lociSE_916_dec"]], ifelse(summ$quantity == "sig_increases", obs[["lociSE_916_inc"]], NA))
summ$obs_g_916 <- ifelse(summ$quantity == "sig_declines", obs[["g_916_dec"]], ifelse(summ$quantity == "sig_increases", obs[["g_916_inc"]], NA))
write.csv(summ, "tmp/e4_stable_bonferroni.csv", row.names = FALSE)
reps <- rbind(data.frame(scheme = "A_pooled_random", Ne = "pooled", rep = seq_len(R), sig_declines = cA$dec, sig_increases = cA$inc,
                         dec_le1 = cA$dec_le1, dec_gt1_le10 = cA$dec_gt1_le10, dec_gt10 = cA$dec_gt10),
              data.frame(scheme = "C_calibrated_k", Ne = "pooled", rep = seq_len(R), sig_declines = cC$dec, sig_increases = cC$inc,
                         dec_le1 = cC$dec_le1, dec_gt1_le10 = cC$dec_gt1_le10, dec_gt10 = cC$dec_gt10),
              data.frame(scheme = "B_Ne_coherent", Ne = as.character(neB), rep = rep(seq_len(J), length(NEs)), sig_declines = cB$dec, sig_increases = cB$inc,
                         dec_le1 = cB$dec_le1, dec_gt1_le10 = cB$dec_gt1_le10, dec_gt10 = cB$dec_gt10))
write.csv(reps, "tmp/e4_stable_bonferroni_reps.csv", row.names = FALSE)
pr <- data.frame(RowID = m$RowID, observation = m$observation, PaperID = m$PaperID, Binomen.rotl = m$Binomen.rotl, Gen.interval = m$Gen.interval,
                 SE.Percent.Change = se, sd_null = m$sd_null, q50_null = m$q50, ratio_sdnull_to_SE = m$sd_null / se, n_draws = m$n_draws,
                 frac_reps_sig_decline_A = rowMeans(cA$decM), frac_reps_sig_increase_A = rowMeans(cA$incM))
pr$frac_draws_sig_decline <- vapply(seq_along(dl), function(i) mean(dl[[i]] / se[i] < -THR), 0)
pr$frac_draws_sig_increase <- vapply(seq_along(dl), function(i) mean(dl[[i]] / se[i] > THR), 0)
pr$obs_z_lociSE <- m$Percent.Change / se
pr <- pr[order(-(pr$frac_draws_sig_decline + pr$frac_draws_sig_increase)), ]
write.csv(pr, "tmp/e4_stable_bonferroni_perrow.csv", row.names = FALSE)

options(width = 250)
cat(sprintf("\nBonferroni |z| > %.3f (916 tests). Observed on the 901 rows: loci-SE %d declines / %d increases (916 rows: %d / %d); Shaw's g %d / %d (916: %d / %d)\n",
            THR, obs[["lociSE_901_dec"]], obs[["lociSE_901_inc"]], obs[["lociSE_916_dec"]], obs[["lociSE_916_inc"]], obs[["g_901_dec"]], obs[["g_901_inc"]], obs[["g_916_dec"]], obs[["g_916_inc"]]))
print(summ %>% filter(!grepl("^N1", quantity)) %>% transmute(scheme, Ne, n_reps, quantity, median, range95 = sprintf("[%g, %g]", lo95, hi95), mean = round(mean, 2), max,
      share_ge1 = round(share_reps_ge1, 3), P_ge_obs_lociSE = signif(p_emp_ge_obs_lociSE_901, 2), P_ge_obs_g = signif(p_emp_ge_obs_g_901, 2)), row.names = FALSE)
cat("\n--- implied N1 ---\n"); print(n1rows %>% transmute(scheme, quantity, n_values, median = signif(median, 3), range95 = sprintf("[%.2g, %.3g]", lo95, hi95), min = signif(min, 2), max = signif(max, 3),
      share_N1_lt_EarlySampleN = round(share_N1_lt_EarlySampleN, 2)), row.names = FALSE)
cat("\n--- rows most often significant under the stable null (per-draw rate) ---\n")
print(head(pr %>% transmute(RowID, Binomen.rotl, Gen.interval = round(Gen.interval, 2), SE = round(SE.Percent.Change, 2), sd_null = round(sd_null, 2),
      ratio = round(ratio_sdnull_to_SE, 2), dec = round(frac_draws_sig_decline, 3), inc = round(frac_draws_sig_increase, 3), obs_z = round(obs_z_lociSE, 2)), 15), row.names = FALSE)
cat(sprintf("\nrows with any significant draw: %d; expected sig per replicate from per-draw rates: declines %.2f, increases %.2f\n",
            sum(pr$frac_draws_sig_decline + pr$frac_draws_sig_increase > 0), sum(pr$frac_draws_sig_decline), sum(pr$frac_draws_sig_increase)))
cat(sprintf("Wrote tmp/e4_stable_bonferroni.csv, tmp/e4_stable_bonferroni_reps.csv, tmp/e4_stable_bonferroni_perrow.csv; runtime %.1f s\n",
            as.numeric(difftime(Sys.time(), t0, units = "secs"))))
