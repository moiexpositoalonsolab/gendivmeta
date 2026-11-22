## 27_lnrr_stable_isoline_mixture.R  (2026-11-22)
## Log-response-ratio (lnRR = ln(He_recent/He_early)) counterparts of the three percentage-scale simulation comparisons that
## the main text and Text S8 read against the pooled estimate, now that the primary estimate is the lnRR model
## (analysis-b3-lnRR-strata-interval_locise.R; back-transformed 100(exp(b)-1)):
##   (a) 12c: stable-population null of the Shaw-style intercept-only model (lnRR ~ 1, random ~PaperID, mev = SE.Log.Change^2,
##       prior R/G V = 1, nu = 0.002) on the 901 clean pi/He rows with matched SMM draws: 60 sweep cells + 240 extra stable cells;
##   (b) 14:  iso-line, the same model refitted under every decline cell of the sweep (change_c <= 0, 15 reps);
##   (c) 15:  mixture (priority 1): a fraction f of rows collapses by 90% (rules A random, B longest interval) + anchors f = 0, 1.
## Per-row SE is the row's observed loci-based SE.Log.Change (../tmp/dfpici_locise.csv); the sweep draws give the row's lnRR.
## Chains nitt 23000 / burnin 3000 / thin 20 as 12c/14/15. Writes NEW files only (tmp/lnrr_*.csv). Raw sweep files are read only.
## Run from nullgeneticloss/ root:  NCORE=8 Rscript R/27_lnrr_stable_isoline_mixture.R
suppressPackageStartupMessages({ library(dplyr); library(MCMCglmm); library(parallel) })
t0 <- Sys.time(); NCORE <- as.integer(Sys.getenv("NCORE", "8")); NITT <- 23000; BURN <- 3000; THIN <- 20; NREP <- 15
FS <- c(0.02, 0.05, 0.10, 0.20, 0.50); COLL <- -0.90
DATA <- file.path("..", "Supporting Data 3 (systematic review dataset)- Final Dataset.csv")
d <- read.csv(DATA, check.names = TRUE, stringsAsFactors = FALSE); d$RowID <- as.character(d$RowID)
d$Gen.interval <- suppressWarnings(as.numeric(d$Gen.interval))
ci <- read.csv(file.path("..", "tmp", "dfpici_locise.csv"), check.names = TRUE, stringsAsFactors = FALSE)
stopifnot(all(c("Log.Change", "SE.Log.Change", "observation", "PaperID") %in% names(ci)))
x <- d[ci$observation, ]
stopifnot(all(x$PaperID == ci$PaperID), all(x$Binomen.rotl == ci$Binomen.rotl), all(abs(x$Early.Diversity - ci$Early.Diversity) < 1e-9))
ci$RowID <- x$RowID
b3 <- read.csv(file.path("..", "tmp", "b3_lnRR_strata_interval_locise.csv"), stringsAsFactors = FALSE)
LREF_RAW <- b3$raw_center[1]; LREF <- 100 * (exp(LREF_RAW) - 1)          # primary lnRR estimate (two chains of 250,000), raw and in %
bt <- function(x) 100 * (exp(x) - 1)
cat(sprintf("Primary lnRR reference: %.5f raw = %.3f%%\n", LREF_RAW, LREF))
prior <- list(R = list(V = 1, nu = 0.002), G = list(G1 = list(V = 1, nu = 0.002)))
fit_int <- function(y, v, paper, seed) { set.seed(seed)
  df <- data.frame(y = y, v = v, PaperID = factor(paper)); df <- df[is.finite(df$y) & is.finite(df$v) & df$v > 0, ]
  mm <- MCMCglmm(y ~ 1, random = ~PaperID, mev = df$v, data = df, prior = prior, nitt = NITT, burnin = BURN, thin = THIN, verbose = FALSE)
  s <- mm$Sol[, "(Intercept)"]; hp <- coda::HPDinterval(s)
  c(mean = mean(s), lo = unname(hp[1]), hi = unname(hp[2]), pMCMC = 2 * min(mean(s > 0), mean(s < 0)), n = nrow(df)) }
read_cells <- function(f, keep, maxrep) { s <- read.csv(f, stringsAsFactors = FALSE)
  s <- s[s$change_c %in% keep & s$rep < maxrep, c("RowID", "Ne_anc", "change_c", "rep", "He_early_sim", "He_recent_sim")]
  s$source <- basename(f); s$RowID <- as.character(s$RowID); s }
sweep_files <- list.files("tmp", pattern = "^micro_sweep_Ne[0-9]+[.]csv$", full.names = TRUE)
extra_files <- list.files("tmp", pattern = "^micro_stable_Ne[0-9]+_reps60[.]csv$", full.names = TRUE)
sweep <- do.call(rbind, lapply(sweep_files, function(f) { s <- read.csv(f, stringsAsFactors = FALSE)
  s <- s[s$change_c <= 0 & s$rep < NREP, c("RowID", "Ne_anc", "change_c", "rep", "He_early_sim", "He_recent_sim")]; s$source <- basename(f); s$RowID <- as.character(s$RowID); s }))
extra <- do.call(rbind, lapply(extra_files, read_cells, keep = 0, maxrep = Inf))
meta <- ci %>% select(RowID, PaperID, SE.Log.Change)
mk <- function(sim) sim %>% filter(is.finite(He_early_sim), is.finite(He_recent_sim), He_early_sim > 1e-9, He_recent_sim > 1e-9) %>%
  inner_join(meta, by = "RowID") %>% mutate(lnrr = log(He_recent_sim / He_early_sim), v = SE.Log.Change^2) %>% filter(is.finite(lnrr), abs(lnrr) < log(11), is.finite(v), v > 0)
ms <- mk(sweep); me <- mk(extra)
rows901 <- unique(ms$RowID[ms$change_c == 0])
cat(sprintf("clean rows with sweep draws: %d (of %d); extra: %d; sweep cells %d; extra stable cells %d\n", length(rows901), nrow(ci), n_distinct(me$RowID),
            nrow(distinct(ms, Ne_anc, change_c, rep)), nrow(distinct(me, source, Ne_anc, rep))))
## observed references with identical settings
o901 <- ci[ci$RowID %in% rows901, ]
obs <- bind_rows(
  data.frame(kind = "observed", source = "dfpici_locise_901", as.list(fit_int(o901$Log.Change, o901$SE.Log.Change^2, o901$PaperID, 1))),
  data.frame(kind = "observed", source = "dfpici_locise_916", as.list(fit_int(ci$Log.Change, ci$SE.Log.Change^2, ci$PaperID, 3))))
obs <- obs %>% mutate(mean_pct = bt(mean), lo_pct = bt(lo), hi_pct = bt(hi))
cat("\nObserved lnRR intercepts:\n"); print(obs, digits = 4)
OBS901 <- obs$mean[obs$source == "dfpici_locise_901"]
run <- function(tab, fun) { res <- mclapply(seq_len(nrow(tab)), function(i) tryCatch(fun(i), error = function(e) conditionMessage(e)), mc.cores = NCORE, mc.preschedule = FALSE)
  bad <- !vapply(res, is.data.frame, logical(1)); if (any(bad)) { cat("Failed fits:", sum(bad), "\n"); print(res[bad][1]) }; bind_rows(res[!bad]) }
iso <- function(x, y, ref) { o <- order(x); x <- x[o]; y <- y[o]; if (y[1] <= ref) return(x[1]); i <- which(y <= ref)[1]; if (is.na(i)) return(NA_real_)
  x[i - 1] + (ref - y[i - 1]) * (x[i] - x[i - 1]) / (y[i] - y[i - 1]) }

## (a) stable null ------------------------------------------------------------------------------------------------------
st_cells <- bind_rows(ms %>% filter(change_c == 0) %>% distinct(source, Ne_anc, rep) %>% mutate(set = "sweep15"),
                      me %>% distinct(source, Ne_anc, rep) %>% mutate(set = "extra60")) %>% arrange(set, Ne_anc, rep)
cat(sprintf("\n(a) stable null: %d fits on %d cores\n", nrow(st_cells), NCORE))
st <- run(st_cells, function(i) { cc <- st_cells[i, ]; dat <- if (cc$set == "sweep15") ms else me
  z <- dat[dat$source == cc$source & dat$Ne_anc == cc$Ne_anc & dat$rep == cc$rep & dat$change_c == 0, ]
  f <- fit_int(z$lnrr, z$v, z$PaperID, 5000 + i)
  data.frame(kind = "simulated_stable", source = cc$set, Ne_anc = cc$Ne_anc, rep = cc$rep, lnrr_mean_rows = mean(z$lnrr), as.list(f)) })
st <- st %>% mutate(mean_pct = bt(mean), lo_pct = bt(lo), hi_pct = bt(hi))
st$settings <- sprintf("nitt %d burnin %d thin %d; prior R/G V=1 nu=0.002; random ~PaperID; mev = SE.Log.Change^2; back-transformed 100(exp(b)-1)", NITT, BURN, THIN)
write.csv(bind_rows(st, obs), "tmp/lnrr_null_stable.csv", row.names = FALSE)
summ_st <- function(r) data.frame(n_fits = nrow(r), mean_pct = mean(r$mean_pct), sd_pct = sd(r$mean_pct), q025_pct = quantile(r$mean_pct, .025), q975_pct = quantile(r$mean_pct, .975),
  min_pct = min(r$mean_pct), max_pct = max(r$mean_pct), frac_sig = mean(r$pMCMC < 0.05), frac_neg_sig = mean(r$pMCMC < 0.05 & r$mean < 0),
  observed_901_pct = bt(OBS901), primary_pct = LREF, frac_null_le_observed = mean(r$mean <= OBS901), frac_null_le_primary = mean(r$mean <= LREF_RAW),
  z_observed = (OBS901 - mean(r$mean)) / sd(r$mean), row.names = NULL)
S <- bind_rows(st %>% group_by(source, Ne_anc) %>% group_modify(~ summ_st(.x)) %>% ungroup(),
               st %>% group_by(source) %>% group_modify(~ summ_st(.x)) %>% ungroup() %>% mutate(Ne_anc = NA_real_),
               summ_st(st) %>% mutate(source = "sweep15+extra60", Ne_anc = NA_real_))
write.csv(S, "tmp/lnrr_null_stable_summary.csv", row.names = FALSE)
cat("\n--- (a) stable-null lnRR intercept, back-transformed % ---\n"); print(as.data.frame(S %>% mutate(across(where(is.numeric), ~ round(.x, 4)))), row.names = FALSE)
cat(sprintf("elapsed %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

## (b) iso-line ---------------------------------------------------------------------------------------------------------
is_cells <- ms %>% distinct(Ne_anc, change_c, rep) %>% arrange(Ne_anc, desc(change_c), rep)
cat(sprintf("\n(b) iso-line: %d fits\n", nrow(is_cells)))
isr <- run(is_cells, function(i) { cc <- is_cells[i, ]; z <- ms[ms$Ne_anc == cc$Ne_anc & ms$change_c == cc$change_c & ms$rep == cc$rep, ]
  f <- fit_int(z$lnrr, z$v, z$PaperID, 10000 + i)
  data.frame(Ne_anc = cc$Ne_anc, change_c = cc$change_c, rep = cc$rep, N = f[["n"]], lnrr_mean_rows = mean(z$lnrr), mcmc = f[["mean"]], mcmc_lo = f[["lo"]], mcmc_hi = f[["hi"]], mcmc_p = f[["pMCMC"]]) })
isr <- isr %>% mutate(mcmc_pct = bt(mcmc))
write.csv(isr, "tmp/lnrr_isoline_clean_perfit.csv", row.names = FALSE)
isc <- isr %>% group_by(Ne_anc, change_c) %>% summarise(n_fits = n(), N_rows = median(N), pct_intercept_mean = mean(mcmc_pct), pct_lo = min(mcmc_pct), pct_hi = max(mcmc_pct),
  pct_intercept_sd = sd(mcmc_pct), frac_sig = mean(mcmc_p < 0.05), frac_le_primary = mean(mcmc <= LREF_RAW), .groups = "drop") %>% arrange(Ne_anc, desc(change_c)) %>% mutate(decline_pct = -100 * change_c)
write.csv(isc, "tmp/lnrr_isoline_clean.csv", row.names = FALSE)
iso_tab <- do.call(rbind, lapply(sort(unique(isc$Ne_anc)), function(ne) { s <- isc[isc$Ne_anc == ne, ]
  data.frame(Ne_anc = ne, ref_primary_pct = LREF, decline_at_primary = iso(s$decline_pct, s$pct_intercept_mean, LREF),
             obs_901_pct = bt(OBS901), decline_at_obs_901 = iso(s$decline_pct, s$pct_intercept_mean, bt(OBS901)),
             pct_stable = s$pct_intercept_mean[s$decline_pct == 0], pct_at_50 = s$pct_intercept_mean[s$decline_pct == 50], pct_at_max_decline = s$pct_intercept_mean[which.max(s$decline_pct)]) }))
write.csv(iso_tab, "tmp/lnrr_isoline_clean_summary.csv", row.names = FALSE)
cat("\n--- (b) iso-line cells (back-transformed %) ---\n"); print(as.data.frame(isc), digits = 3); cat("\nIso-lines:\n"); print(iso_tab, digits = 3)
cat(sprintf("elapsed %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

## (c) mixture, priority 1 ------------------------------------------------------------------------------------------------
rows_cl <- rows901; info <- d[match(rows_cl, d$RowID), c("RowID", "Gen.interval")]
se_cl <- ci$SE.Log.Change[match(rows_cl, ci$RowID)]; paper_cl <- ci$PaperID[match(rows_cl, ci$RowID)]
LN <- setNames(ms$lnrr, paste(ms$RowID, ms$Ne_anc, ms$change_c, ms$rep))
pick <- function(rows, f, rule, seed) { set.seed(seed); n <- length(rows); k <- round(f * n); if (k == 0) return(character(0)); if (k >= n) return(rows)
  if (rule == "A_random") return(sample(rows, k))
  gi <- ifelse(is.na(info$Gen.interval), -Inf, info$Gen.interval); rows[order(-gi, runif(n))[seq_len(k)]] }
mix <- function(rows, S, ne, r) { y <- LN[paste(rows, ne, 0, r)]; inS <- rows %in% S; y[inS] <- LN[paste(rows[inS], ne, COLL, r)]; unname(y) }
NES <- sort(unique(ms$Ne_anc))
tk <- rbind(expand.grid(rep = 0:(NREP - 1), f = FS, rule = c("A_random", "B_longest_interval"), Ne_anc = NES, stringsAsFactors = FALSE),
            expand.grid(rep = 0:(NREP - 1), f = c(0, 1), rule = "anchor", Ne_anc = NES, stringsAsFactors = FALSE)); tk$id <- seq_len(nrow(tk))
cat(sprintf("\n(c) mixture: %d fits\n", nrow(tk)))
mx <- run(tk, function(i) { z <- tk[i, ]; rl <- if (z$rule == "anchor") "A_random" else z$rule
  S <- pick(rows_cl, z$f, rl, 1e5 + i); y <- mix(rows_cl, S, z$Ne_anc, z$rep); f <- fit_int(y, se_cl^2, paper_cl, 7e5 + i)
  data.frame(z, f_real = length(S) / length(rows_cl), N = f[["n"]], mcmc = f[["mean"]], mcmc_lo = f[["lo"]], mcmc_hi = f[["hi"]], mcmc_p = f[["pMCMC"]], row.names = NULL) })
mx <- mx %>% mutate(mcmc_pct = bt(mcmc)); write.csv(mx, "tmp/lnrr_mixture_perfit.csv", row.names = FALSE)
anc <- mx[mx$rule == "anchor", ]; anc_all <- do.call(rbind, lapply(c("A_random", "B_longest_interval"), function(r) { a <- anc; a$rule <- r; a }))
cell <- rbind(mx[mx$rule != "anchor", ], anc_all) %>% group_by(Ne_anc, rule, f) %>%
  summarise(n_fits = n(), f_real = mean(f_real), N = median(N), pct_mcmc_mean = mean(mcmc_pct), pct_mcmc_lo = quantile(mcmc_pct, .025), pct_mcmc_hi = quantile(mcmc_pct, .975),
            frac_sig_neg = mean(mcmc_p < 0.05 & mcmc < 0), frac_le_primary = mean(mcmc <= LREF_RAW), .groups = "drop") %>% mutate(collapse = COLL) %>% arrange(rule, Ne_anc, f)
write.csv(cell, "tmp/lnrr_mixture_cells.csv", row.names = FALSE)
msum <- cell %>% group_by(Ne_anc, rule) %>% summarise(ref_primary_pct = LREF, f_at_primary = iso(f_real, pct_mcmc_mean, LREF), f_at_obs_901 = iso(f_real, pct_mcmc_mean, bt(OBS901)),
  mcmc_at_f0.05 = pct_mcmc_mean[which.min(abs(f - 0.05))], mcmc_at_f0.10 = pct_mcmc_mean[which.min(abs(f - 0.10))], mcmc_at_f1 = pct_mcmc_mean[which.max(f)], .groups = "drop")
write.csv(msum, "tmp/lnrr_mixture_summary.csv", row.names = FALSE)
options(width = 200); cat("\n--- (c) mixture cells (back-transformed %) ---\n"); print(as.data.frame(cell), digits = 3); cat("\nf at which the mean recovered value reaches the primary estimate:\n"); print(as.data.frame(msum), digits = 3)
cat(sprintf("\nDone in %.1f min. Wrote tmp/lnrr_null_stable*.csv, tmp/lnrr_isoline_clean*.csv, tmp/lnrr_mixture*.csv\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
