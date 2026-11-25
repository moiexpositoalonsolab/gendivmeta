## 30_signflip_null_by_stratum.R  (2026-11-25)
## Paper-level sign-flip null (as R/29 part A) for the generation strata drawn in Fig. 1d (<=1, 1-2, 2-10, >10 generations), so that the
## figure can show, for each stratum, the range of the pooled change expected when changes are symmetric about zero with the dispersion and
## paper clustering of the data. Also the same null for the share of declines (all rows and the two halves at the median interval),
## and how much noise the simulation misses at <= 1 generation, like for like on the same rows.
## Estimators: the paper's MCMCglmm model (lnRR ~ 1, random ~PaperID, mev = SE^2, weak prior; nitt 13000; 300 flips) and DerSimonian-Laird (4000 flips).
## Output: tmp/realistic_null_strata.csv, tmp/realistic_null_share.csv, tmp/realistic_null_calibration.csv, tmp/realistic_null_asymmetry.csv.   Run from nullgeneticloss/:  NCORE=8 Rscript R/30_signflip_null_by_stratum.R
suppressPackageStartupMessages({ library(MCMCglmm); library(parallel) })
t0 <- Sys.time(); NCORE <- as.integer(Sys.getenv("NCORE", "8")); NITT <- 13000; BURN <- 3000; THIN <- 10; set.seed(20261126)
d <- read.csv(file.path("..", "Supporting Data 3 (systematic review dataset)- Final Dataset.csv"), check.names = TRUE, stringsAsFactors = FALSE); d$RowID <- as.character(d$RowID)
ci <- read.csv(file.path("..", "tmp", "dfpici_locise.csv"), check.names = TRUE, stringsAsFactors = FALSE); ci$RowID <- d$RowID[ci$observation]
w <- ci[is.finite(ci$Log.Change) & is.finite(ci$SE.Log.Change) & ci$SE.Log.Change > 0, ]; w$v <- w$SE.Log.Change^2
bt <- function(x) 100 * (exp(x) - 1)
prior <- list(R = list(V = 1, nu = 0.002), G = list(G1 = list(V = 1, nu = 0.002)))
mcfit <- function(y, v, paper, seed) { set.seed(seed); df <- data.frame(y = y, v = v, PaperID = factor(paper))
  mean(MCMCglmm(y ~ 1, random = ~PaperID, mev = df$v, data = df, prior = prior, nitt = NITT, burnin = BURN, thin = THIN, verbose = FALSE)$Sol[, 1]) }
dl <- function(y, v) { wi <- 1 / v; mu0 <- sum(wi * y) / sum(wi); tau2 <- max(0, (sum(wi * (y - mu0)^2) - (length(y) - 1)) / (sum(wi) - sum(wi^2) / sum(wi))); ws <- 1 / (v + tau2); sum(ws * y) / sum(ws) }
out <- list(); add <- function(set, est, n, nrow_, npap, obs, x) { q <- quantile(x, c(.025, .975)); out[[length(out) + 1]] <<- data.frame(null = "A sign-flip by paper", set, estimator = est, n_null = n, n_rows = nrow_, n_papers = npap,
  observed_pct = bt(obs), null_q025 = bt(q[1]), null_q975 = bt(q[2]), null_sd_pct = 100 * sd(x), p_two_sided = (1 + sum(abs(x) >= abs(obs))) / (1 + length(x)), row.names = NULL) }
g <- w$Gen.interval
sets <- list("<=1 gen" = g <= 1, "1-2 gen" = g > 1 & g <= 2, "2-10 gen" = g > 2 & g <= 10, ">10 gen" = g > 10)
for (s in names(sets)) { z <- w[sets[[s]], ]; pid <- as.integer(factor(z$PaperID)); np <- max(pid)
  x <- replicate(4000, dl(z$Log.Change * sample(c(-1, 1), np, TRUE)[pid], z$v)); add(s, "DerSimonian-Laird", 4000, nrow(z), np, dl(z$Log.Change, z$v), x)
  obs_mc <- mcfit(z$Log.Change, z$v, z$PaperID, 1)
  x <- unlist(mclapply(1:300, function(i) { set.seed(100 + i); mcfit(z$Log.Change * sample(c(-1, 1), np, TRUE)[pid], z$v, z$PaperID, 200 + i) }, mc.cores = NCORE))
  add(s, "MCMCglmm", 300, nrow(z), np, obs_mc, x); cat(s, "done\n") }
res <- do.call(rbind, out); write.csv(res, "tmp/realistic_null_strata.csv", row.names = FALSE)

## share of declines among the rows that changed, under the same null (all 916 clean rows with a finite log ratio; no standard error needed)
a <- ci[is.finite(ci$Log.Change) & ci$Log.Change != 0, ]; ga <- a$Gen.interval
sh <- do.call(rbind, lapply(list(all = rep(TRUE, nrow(a)), "<=2 gen" = ga <= 2, ">2 gen" = ga > 2), function(k) { z <- a[k, ]; pid <- as.integer(factor(z$PaperID)); np <- max(pid); obs <- mean(z$Log.Change < 0)
  x <- replicate(20000, mean(z$Log.Change * sample(c(-1, 1), np, TRUE)[pid] < 0)); q <- quantile(x, c(.025, .975))
  data.frame(n_rows = nrow(z), n_papers = np, observed_share = obs, null_q025 = q[1], null_q975 = q[2], null_sd = sd(x), p_two_sided = (1 + sum(abs(x - 0.5) >= abs(obs - 0.5))) / (1 + length(x))) }))
sh <- cbind(set = c("all", "<=2 gen", ">2 gen"), sh); write.csv(sh, "tmp/realistic_null_share.csv", row.names = FALSE)

## how much noise the simulation misses, like for like: the 317 clean rows spanning <= 1 generation (no demographic change expected), observed against
## the same rows in each of the 300 simulated stable datasets (robust SD across rows = 1.4826 x MAD); per-row null SD from R/11 (tmp/calibrated_tails.csv)
suppressPackageStartupMessages(library(dplyr))
rd <- function(f, maxrep = Inf) { x <- read.csv(f, stringsAsFactors = FALSE); x <- x[x$change_c == 0 & x$rep < maxrep, c("RowID", "Ne_anc", "rep", "He_early_sim", "He_recent_sim")]; x$src <- basename(f); x$RowID <- as.character(x$RowID); x }
sim <- rbind(do.call(rbind, lapply(list.files("tmp", pattern = "^micro_sweep_Ne[0-9]+[.]csv$", full.names = TRUE), rd, maxrep = 15)),
             do.call(rbind, lapply(list.files("tmp", pattern = "^micro_stable_Ne[0-9]+_reps60[.]csv$", full.names = TRUE), rd)))
m <- sim %>% filter(is.finite(He_early_sim), is.finite(He_recent_sim), He_early_sim > 1e-9, He_recent_sim > 1e-9) %>% inner_join(w[, c("RowID", "PaperID", "Gen.interval")], by = "RowID") %>%
  mutate(lnrr = log(He_recent_sim / He_early_sim), cell = paste(src, Ne_anc, rep)) %>% filter(is.finite(lnrr), abs(lnrr) < log(11))
rsd <- function(x) mad(x, constant = 1.4826); le1 <- m[m$Gen.interval <= 1, ]; o1 <- w[w$RowID %in% unique(le1$RowID) & w$Gen.interval <= 1, ]
sim_r <- median(tapply(le1$lnrr, le1$cell, rsd)); pp <- split(seq_len(nrow(o1)), o1$PaperID); set.seed(1)
kb <- replicate(4000, rsd(o1$Log.Change[unlist(pp[sample.int(length(pp), replace = TRUE)])]) / sim_r)
ct <- read.csv("tmp/calibrated_tails.csv", stringsAsFactors = FALSE); c1 <- ct[ct$Gen.interval <= 1, ]
iq <- function(x) IQR(x) / 1.349                                                # the robust SD quoted in the detection-floor text (4.6%) is IQR-based
cal <- data.frame(stat = c("n_rows_le1", "obs_rsd_lnrr", "sim_rsd_lnrr", "k", "k_lo", "k_hi", "obs_rsd_pct", "sim_rowsd_pct_le1", "sim_rowsd_pct_all", "nonsampling_sd_pct", "k_standardised",
                           "obs_iqrsd_pct", "sim_iqrsd_pct_le1", "sim_iqrsd_pct_all", "nonsampling_iqrsd_pct"),
  value = c(nrow(o1), rsd(o1$Log.Change), sim_r, rsd(o1$Log.Change) / sim_r, quantile(kb, .025), quantile(kb, .975), rsd(c1$Percent.Change), median(c1$sd_null), median(ct$sd_null),
            sqrt(rsd(c1$Percent.Change)^2 - median(c1$sd_null)^2), rsd(c1$z),
            iq(c1$Percent.Change), median(c1$iqr_null) / 1.349, median(ct$iqr_null) / 1.349, sqrt(iq(c1$Percent.Change)^2 - (median(c1$iqr_null) / 1.349)^2)))
write.csv(cal, "tmp/realistic_null_calibration.csv", row.names = FALSE); cal$value <- round(cal$value, 4); print(cal, row.names = FALSE)

## error that is not symmetric about zero is not covered by any of these nulls. Two descriptive checks (as printed by R/29 part C), saved for the supplement:
## an Egger-type regression of the log ratio on its standard error (weighted, paper-clustered sandwich) and the pooled estimate by precision third
eg <- lm(Log.Change ~ SE.Log.Change, data = w, weights = 1 / v); X <- model.matrix(eg); u <- X * residuals(eg) * (1 / w$v)
bread <- solve(t(X) %*% (X / w$v)); V <- bread %*% crossprod(rowsum(u, w$PaperID)) %*% bread
w$prec <- cut(w$SE.Log.Change, quantile(w$SE.Log.Change, 0:3 / 3), include.lowest = TRUE, labels = c("most precise third", "middle third", "least precise third"))
asy <- rbind(data.frame(stat = c("egger_slope", "egger_se", "egger_z", "egger_intercept_pct"), value = c(coef(eg)[2], sqrt(V[2, 2]), coef(eg)[2] / sqrt(V[2, 2]), bt(coef(eg)[1]))),
             do.call(rbind, lapply(levels(w$prec), function(gp) { z <- w[w$prec == gp, ]; data.frame(stat = paste(c("n", "dl_pct", "median_pct", "share_declines"), gp), value = c(nrow(z), bt(dl(z$Log.Change, z$v)), bt(median(z$Log.Change)), mean(z$Log.Change[z$Log.Change != 0] < 0))) })))
write.csv(asy, "tmp/realistic_null_asymmetry.csv", row.names = FALSE); asy$value <- round(asy$value, 4); print(asy, row.names = FALSE)

## lower edge of the realistic null for all rows (R/29, sign-flip, MCMCglmm), against which the iso-line of R/27 is read in the supplement
rn <- read.csv("tmp/realistic_null.csv", stringsAsFactors = FALSE); edge <- rn$null_q025[rn$null == "A sign-flip by paper" & rn$set == "all" & rn$estimator == "MCMCglmm"]
cat(sprintf("\nlower edge of the realistic null, all rows: %.2f%%\n", edge))
options(width = 200); res[, 7:11] <- round(res[, 7:11], 3); print(res, row.names = FALSE); sh[, 4:8] <- round(sh[, 4:8], 4); print(sh, row.names = FALSE)
cat(sprintf("Done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
