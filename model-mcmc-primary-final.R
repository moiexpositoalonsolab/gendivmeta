## model-mcmc-primary-final.R  (E2, 2026-10-25)
## Final long-chain fits of the primary models under the loci-based SE convention (E0: tmp/dfpici_locise.csv, tmp/dfmci_locise.csv).
##   m2_pweak : Percent.Change ~ 1, random = ~PaperID, mev = SE.Percent.Change^2, prior R/G V = 1, nu = 0.002 (Table S7 headline design)
##   log_gen  : Percent.Change ~ L.Gen, same random effect and prior; L.Gen = log2(max(Gen.interval, 0.1)) - log2(median Gen.interval),
##              so the intercept is the change at the median interval and the slope the change per doubling (model-mcmc-logt.R).
##   m2_pweak_indivSE : m2_pweak with the OLD individuals-based SE (SE.Percent.Change.individuals), same rows, for a same-chain contrast.
## Sets: pi/He clean (916 rows) and AR/A clean (785 rows). Two chains per model, nitt 250000, burnin 50000, thin 100 (2,000 samples per
## chain), seeds 20261024 (chain 1) and 20261025 (chain 2). Pooled posterior mean/median, 95% HPD, pMCMC, ESS (coda, summed over chains),
## Gelman-Rubin (point, upper 97.5%), Geweke z per chain, DIC per chain, variance components (PaperID, units) and the heterogeneity share
## (s2_paper + s2_units) / (s2_paper + s2_units + median SE^2). Predictions of the log_gen model at 1, 2, 5, 10, 20, 50 generations.
## Outputs (new): tmp/primary_final.csv (one row per model x term), tmp/primary_final_chains.csv, tmp/primary_final_predictions.csv,
##                tmp/primary_final_samples.rda (pooled Sol/VCV samples per model).   Run from gendivmeta/:  NCORE=6 Rscript model-mcmc-primary-final.R
suppressPackageStartupMessages({ library(dplyr); library(MCMCglmm); library(coda); library(parallel) })
source("functions-gendivmeta.R")
NITT <- 250000; BURN <- 50000; THIN <- 100; NCORE <- as.integer(Sys.getenv("NCORE", "6")); SEEDS <- c(20261024, 20261025)
pweak <- list(R = list(V = 1, nu = 0.002), G = list(G1 = list(V = 1, nu = 0.002)))
prep <- function(f) { df <- read.csv(f, check.names = TRUE, stringsAsFactors = FALSE)
  df <- df[is.finite(df$Percent.Change) & is.finite(df$SE.Percent.Change) & df$SE.Percent.Change > 0, ]
  df$Gen.interval <- as.numeric(df$Gen.interval); med <- median(df$Gen.interval, na.rm = TRUE)
  df$L.Gen <- log2(pmax(df$Gen.interval, 0.1)) - log2(med); attr(df, "median_gen") <- med; df }
sets <- list(piHe = prep("tmp/dfpici_locise.csv"), ARA = prep("tmp/dfmci_locise.csv"))
grid <- expand.grid(set = c("piHe", "ARA"), model = c("m2_pweak", "log_gen", "m2_pweak_indivSE"), chain = 1:2, stringsAsFactors = FALSE)
fit_one <- function(i) { g <- grid[i, ]; df <- sets[[g$set]]
  fe <- if (g$model == "log_gen") "L.Gen" else NULL
  secol <- if (g$model == "m2_pweak_indivSE") "SE.Percent.Change.individuals" else "SE.Percent.Change"
  if (!is.null(fe)) df <- df[is.finite(df$L.Gen), ]
  df <- df[is.finite(df[[secol]]) & df[[secol]] > 0, ]
  set.seed(SEEDS[g$chain]); t1 <- Sys.time()
  m <- metamcmc(df, variable = "Percent.Change", se = secol, fixed_effects = fe, random_effects = c("PaperID"), prior = pweak,
                nitt = NITT, burnin = BURN, thin = THIN)
  list(set = g$set, model = g$model, chain = g$chain, N = nrow(df), n_papers = dplyr::n_distinct(df$PaperID), median_gen = attr(df, "median_gen"),
       med_se2 = median(df[[secol]]^2), Sol = m$Sol, VCV = m$VCV, DIC = m$DIC, minutes = as.numeric(difftime(Sys.time(), t1, units = "mins"))) }
cat(sprintf("Fitting %d chains (nitt %d, burnin %d, thin %d) on %d cores\n", nrow(grid), NITT, BURN, THIN, NCORE))
t0 <- Sys.time()
fits <- mclapply(seq_len(nrow(grid)), fit_one, mc.cores = NCORE, mc.preschedule = FALSE)
bad <- vapply(fits, function(f) !is.list(f) || is.null(f$Sol), logical(1)); if (any(bad)) { cat("Failed chains:\n"); print(fits[bad]) }
fits <- fits[!bad]
cat(sprintf("all chains done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
key <- sapply(fits, function(f) paste(f$set, f$model))
pm <- function(s) 2 * min(mean(s > 0), mean(s < 0))
rows <- list(); chains <- list(); preds <- list(); samples <- list()
for (k in unique(key)) { fk <- fits[key == k]; fk <- fk[order(sapply(fk, `[[`, "chain"))]
  sol <- mcmc.list(lapply(fk, function(f) as.mcmc(f$Sol))); vcv <- mcmc.list(lapply(fk, function(f) as.mcmc(f$VCV)))
  pooled_sol <- do.call(rbind, lapply(fk, function(f) as.matrix(f$Sol))); pooled_vcv <- do.call(rbind, lapply(fk, function(f) as.matrix(f$VCV)))
  samples[[k]] <- list(Sol = pooled_sol, VCV = pooled_vcv, N = fk[[1]]$N, median_gen = fk[[1]]$median_gen, med_se2 = fk[[1]]$med_se2)
  gr <- tryCatch(gelman.diag(sol, autoburnin = FALSE, multivariate = FALSE)$psrf, error = function(e) matrix(NA, ncol(pooled_sol), 2, dimnames = list(colnames(pooled_sol), NULL)))
  ess <- effectiveSize(sol); gw <- lapply(sol, function(ch) geweke.diag(ch)$z)
  vp <- pooled_vcv[, "PaperID"]; vu <- pooled_vcv[, "units"]; het <- (vp + vu) / (vp + vu + fk[[1]]$med_se2)
  hp <- function(v) { h <- HPDinterval(as.mcmc(v)); c(h[1], h[2]) }
  for (term in colnames(pooled_sol)) { s <- pooled_sol[, term]; h <- hp(s)
    rows[[length(rows) + 1]] <- data.frame(set = fk[[1]]$set, model = fk[[1]]$model, term = term, N = fk[[1]]$N, n_papers = fk[[1]]$n_papers, median_gen = fk[[1]]$median_gen,
      n_chains = length(fk), samples_per_chain = nrow(fk[[1]]$Sol), nitt = NITT, burnin = BURN, thin = THIN,
      mean = mean(s), median = median(s), sd = sd(s), hpd_lo = h[1], hpd_hi = h[2], pMCMC = pm(s), ESS = unname(ess[term]),
      GR_point = gr[term, 1], GR_upper = gr[term, 2], geweke_z_chain1 = gw[[1]][term], geweke_z_chain2 = if (length(gw) > 1) gw[[2]][term] else NA,
      chain1_mean = mean(fk[[1]]$Sol[, term]), chain2_mean = if (length(fk) > 1) mean(fk[[2]]$Sol[, term]) else NA,
      DIC_chain1 = fk[[1]]$DIC, DIC_chain2 = if (length(fk) > 1) fk[[2]]$DIC else NA,
      var_paper = mean(vp), var_paper_lo = hp(vp)[1], var_paper_hi = hp(vp)[2], var_units = mean(vu), var_units_lo = hp(vu)[1], var_units_hi = hp(vu)[2],
      het_share = mean(het), het_share_lo = hp(het)[1], het_share_hi = hp(het)[2], median_se2 = fk[[1]]$med_se2,
      GR_var_paper = tryCatch(gelman.diag(mcmc.list(lapply(vcv, function(v) v[, "PaperID", drop = FALSE])), autoburnin = FALSE)$psrf[1], error = function(e) NA),
      ESS_var_paper = unname(effectiveSize(vcv)["PaperID"]), ESS_var_units = unname(effectiveSize(vcv)["units"]),
      minutes_total = sum(sapply(fk, `[[`, "minutes")), row.names = NULL) }
  for (f in fk) for (term in colnames(f$Sol)) { s <- f$Sol[, term]; h <- hp(s)
    chains[[length(chains) + 1]] <- data.frame(set = f$set, model = f$model, chain = f$chain, seed = SEEDS[f$chain], term = term, N = f$N, mean = mean(s), hpd_lo = h[1], hpd_hi = h[2],
                                               pMCMC = pm(s), ESS = unname(effectiveSize(as.mcmc(s))), DIC = f$DIC, minutes = f$minutes, row.names = NULL) }
  if (fk[[1]]$model == "log_gen") { med <- fk[[1]]$median_gen
    for (t in c(1, 2, 5, 10, 20, 50)) { p <- pooled_sol[, "(Intercept)"] + pooled_sol[, "L.Gen"] * (log2(t) - log2(med)); h <- hp(p)
      preds[[length(preds) + 1]] <- data.frame(set = fk[[1]]$set, model = "log_gen", t_generations = t, fit = mean(p), hpd_lo = h[1], hpd_hi = h[2], pMCMC = pm(p), row.names = NULL) } }
}
res <- bind_rows(rows); ch <- bind_rows(chains); pr <- bind_rows(preds)
write.csv(res, "tmp/primary_final.csv", row.names = FALSE); write.csv(ch, "tmp/primary_final_chains.csv", row.names = FALSE); write.csv(pr, "tmp/primary_final_predictions.csv", row.names = FALSE)
save(samples, file = "tmp/primary_final_samples.rda")
cat("\n--- primary final (pooled over 2 chains) ---\n")
print(res %>% transmute(set, model, term, N, est = sprintf("%.2f [%.2f, %.2f]", mean, hpd_lo, hpd_hi), pMCMC = signif(pMCMC, 2), ESS = round(ESS), GR = round(GR_point, 3), GR_up = round(GR_upper, 3),
                        gw1 = round(geweke_z_chain1, 2), gw2 = round(geweke_z_chain2, 2), ch1 = round(chain1_mean, 3), ch2 = round(chain2_mean, 3), DIC1 = round(DIC_chain1, 1), DIC2 = round(DIC_chain2, 1),
                        var_paper = round(var_paper, 2), var_units = round(var_units, 2), het = sprintf("%.2f [%.2f, %.2f]", het_share, het_share_lo, het_share_hi), min = round(minutes_total, 1)) %>% as.data.frame(), row.names = FALSE)
cat("\n--- log_gen predictions ---\n"); print(as.data.frame(pr %>% mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)
cat("\nWrote tmp/primary_final.csv, tmp/primary_final_chains.csv, tmp/primary_final_predictions.csv, tmp/primary_final_samples.rda\n")
