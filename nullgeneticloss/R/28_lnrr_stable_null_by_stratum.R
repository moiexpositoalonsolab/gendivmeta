## 28_lnrr_stable_null_by_stratum.R  (2026-11-23)
## Stable-population null of the intercept-only log-ratio model (lnRR ~ 1, random ~PaperID, mev = SE.Log.Change^2, weak prior),
## fitted separately to the rows of each generation stratum (<=1, <=2, >2 generations) in each of the 300 stable replicate datasets
## (as R/27 part (a), which uses all 901 rows). Answers: is the observed pooled change of the short-interval half of the data
## distinguishable from what sampling noise alone produces on the same rows? Also the share of declines per stratum and replicate.
## Output: tmp/lnrr_null_stable_by_stratum.csv, tmp/lnrr_null_stable_by_stratum_summary.csv.  Run from nullgeneticloss/: NCORE=8 Rscript R/28_...
suppressPackageStartupMessages({ library(dplyr); library(MCMCglmm); library(parallel) })
t0 <- Sys.time(); NCORE <- as.integer(Sys.getenv("NCORE", "8")); NITT <- 23000; BURN <- 3000; THIN <- 20
d <- read.csv(file.path("..", "Supporting Data 3 (systematic review dataset)- Final Dataset.csv"), check.names = TRUE, stringsAsFactors = FALSE); d$RowID <- as.character(d$RowID)
ci <- read.csv(file.path("..", "tmp", "dfpici_locise.csv"), check.names = TRUE, stringsAsFactors = FALSE); ci$RowID <- d$RowID[ci$observation]
bt <- function(x) 100 * (exp(x) - 1)
prior <- list(R = list(V = 1, nu = 0.002), G = list(G1 = list(V = 1, nu = 0.002)))
fit_int <- function(y, v, paper, seed) { set.seed(seed); df <- data.frame(y = y, v = v, PaperID = factor(paper)); df <- df[is.finite(df$y) & is.finite(df$v) & df$v > 0, ]
  mm <- MCMCglmm(y ~ 1, random = ~PaperID, mev = df$v, data = df, prior = prior, nitt = NITT, burnin = BURN, thin = THIN, verbose = FALSE)
  s <- mm$Sol[, 1]; hp <- coda::HPDinterval(s); c(mean = mean(s), lo = unname(hp[1]), hi = unname(hp[2]), pMCMC = 2 * min(mean(s > 0), mean(s < 0)), n = nrow(df)) }
rd <- function(f, maxrep = Inf) { s <- read.csv(f, stringsAsFactors = FALSE); s <- s[s$change_c == 0 & s$rep < maxrep, c("RowID", "Ne_anc", "rep", "He_early_sim", "He_recent_sim")]; s$src <- basename(f); s$RowID <- as.character(s$RowID); s }
sim <- rbind(do.call(rbind, lapply(list.files("tmp", pattern = "^micro_sweep_Ne[0-9]+[.]csv$", full.names = TRUE), rd, maxrep = 15)),
             do.call(rbind, lapply(list.files("tmp", pattern = "^micro_stable_Ne[0-9]+_reps60[.]csv$", full.names = TRUE), rd)))
m <- sim %>% filter(is.finite(He_early_sim), is.finite(He_recent_sim), He_early_sim > 1e-9, He_recent_sim > 1e-9) %>%
  inner_join(ci[, c("RowID", "PaperID", "SE.Log.Change", "Gen.interval")], by = "RowID") %>% mutate(lnrr = log(He_recent_sim / He_early_sim), v = SE.Log.Change^2) %>%
  filter(is.finite(lnrr), abs(lnrr) < log(11), is.finite(v), v > 0)
strata <- list("<=1" = function(g) g <= 1, "<=2" = function(g) g <= 2, ">2" = function(g) g > 2)
obs <- ci[ci$RowID %in% unique(m$RowID), ]
share <- function(x) { x <- x[x != 0]; mean(x < 0) }
O <- do.call(rbind, lapply(names(strata), function(s) { z <- obs[strata[[s]](obs$Gen.interval), ]; f <- fit_int(z$Log.Change, z$SE.Log.Change^2, z$PaperID, 11)
  data.frame(stratum = s, n_rows = nrow(z), obs_pct = bt(f[["mean"]]), obs_lo = bt(f[["lo"]]), obs_hi = bt(f[["hi"]]), obs_pMCMC = f[["pMCMC"]], obs_share_declines = share(z$Log.Change)) }))
cells <- m %>% distinct(src, Ne_anc, rep); tasks <- merge(cells, data.frame(stratum = names(strata), stringsAsFactors = FALSE))
cat(sprintf("%d fits on %d cores\n", nrow(tasks), NCORE))
res <- mclapply(seq_len(nrow(tasks)), function(i) { tk <- tasks[i, ]; z <- m[m$src == tk$src & m$Ne_anc == tk$Ne_anc & m$rep == tk$rep, ]; z <- z[strata[[tk$stratum]](z$Gen.interval), ]
  f <- fit_int(z$lnrr, z$v, z$PaperID, 9000 + i); data.frame(tk, n = f[["n"]], mean = f[["mean"]], pct = bt(f[["mean"]]), pMCMC = f[["pMCMC"]], share_declines = share(z$lnrr)) }, mc.cores = NCORE, mc.preschedule = FALSE)
res <- bind_rows(res[vapply(res, is.data.frame, logical(1))]); write.csv(res, "tmp/lnrr_null_stable_by_stratum.csv", row.names = FALSE)
S <- res %>% group_by(stratum) %>% summarise(n_fits = n(), null_mean_pct = mean(pct), null_q025 = quantile(pct, .025), null_q975 = quantile(pct, .975), null_min = min(pct), null_max = max(pct),
  null_frac_sig = mean(pMCMC < 0.05), share_q025 = quantile(share_declines, .025), share_q975 = quantile(share_declines, .975), .groups = "drop") %>% inner_join(O, by = "stratum")
S$frac_null_le_obs <- sapply(S$stratum, function(s) mean(res$pct[res$stratum == s] <= S$obs_pct[S$stratum == s]))
S$frac_null_share_ge_obs <- sapply(S$stratum, function(s) mean(res$share_declines[res$stratum == s] >= S$obs_share_declines[S$stratum == s]))
write.csv(S, "tmp/lnrr_null_stable_by_stratum_summary.csv", row.names = FALSE)
options(width = 220); print(as.data.frame(S %>% mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)
cat(sprintf("Done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
