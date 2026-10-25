# analysis-e3-heterogeneity.R  (side task E3, 2026-10-25)
# Heterogeneity of clean pi/He % change under ruling R1 (loci-based SE; E0's tmp/dfpici_locise.csv, 916 rows).
# (i) Primary model m2: Percent.Change ~ 1, random = ~PaperID, weak prior (R and G: V = 1, nu = 0.002), mev = SE^2.
#     Refit here (nitt 100,000, burnin 10,000, thin 45; seed 20261024). Also read E2's final chain (tmp/primary_final_samples.rda,
#     2 chains x 250k) if present, as a cross-check.
#     95% prediction interval (PI) for the true change of a new observation from a new paper (C1 §3 M-a):
#       plug-in   : mean(b0) +- 1.96 sqrt(mean(V_PaperID) + mean(V_units))
#       limits    : posterior mean and 95% HPD of b0_s -+ 1.96 sqrt(V_PaperID,s + V_units,s) over draws s
#       predictive: 2.5/97.5% quantiles of theta_new,s ~ N(b0_s, V_PaperID,s + V_units,s) (integrates parameter uncertainty)
#     tau_MCMC = sqrt(V_PaperID + V_units); I2_MCMC = tau^2 / (tau^2 + s2), s2 = Higgins-Thompson typical within-study variance.
#     The sampling-variance column "sqrt(mev):sqrt(mev).meta" (fixed at 1) is excluded from all sums.
# (ii) DerSimonian-Laird (observation level, no paper clustering): tau, tau^2, I^2, Q, the DL mean, and the DL prediction interval
#     mu +- t_{k-2, 0.975} sqrt(tau^2 + SE(mu)^2) (Higgins, Thompson & Spiegelhalter 2009), plus mu +- 1.96 tau;
#     on all clean pi/He rows and by generation stratum (<=1, (1,2], (2,10], >10 generations).
# Output: tmp/e3_heterogeneity.csv
suppressPackageStartupMessages({library(MCMCglmm); library(coda)})
setwd("/Users/moisesexpositoalonso/Google Drive/masterprojects/extinction/Response-GenDivMetaAnalysis/gendivmeta")
t0 <- Sys.time()
d <- read.csv("tmp/dfpici_locise.csv")
d <- d[is.finite(d$Percent.Change) & is.finite(d$SE.Percent.Change) & d$SE.Percent.Change > 0, ]
d$PaperID <- factor(d$PaperID); d$v <- d$SE.Percent.Change^2
s2_typical <- function(v) { w <- 1 / v; k <- length(w); (k - 1) * sum(w) / (sum(w)^2 - sum(w^2)) }

## ---------- (i) MCMC m2 ----------
pi_rows <- function(b, vp, vu, tag, n, extra = "") {
  vt <- vp + vu; lo <- b - 1.96 * sqrt(vt); hi <- b + 1.96 * sqrt(vt)
  set.seed(20261024); th <- rnorm(length(b), b, sqrt(vt))
  hb <- HPDinterval(as.mcmc(b)); hl <- HPDinterval(as.mcmc(lo)); hh <- HPDinterval(as.mcmc(hi)); ht <- HPDinterval(as.mcmc(sqrt(vt)))
  s2 <- s2_typical(d$v)
  data.frame(method = tag, set = "clean pi/He", stratum = "all", k = n, n_papers = nlevels(d$PaperID),
             mean = mean(b), mean_lo = hb[1], mean_hi = hb[2], pMCMC = 2 * min(mean(b < 0), mean(b > 0)),
             V_paper = mean(vp), V_units = mean(vu), tau = sqrt(mean(vt)), tau_post_mean = mean(sqrt(vt)), tau_lo = ht[1], tau_hi = ht[2],
             tau2 = mean(vt), I2 = mean(vt) / (mean(vt) + s2), Q = NA, s2_typical = s2,
             PI_lo = mean(b) - 1.96 * sqrt(mean(vt)), PI_hi = mean(b) + 1.96 * sqrt(mean(vt)),
             PI_lo_postmean = mean(lo), PI_lo_hpd_lo = hl[1], PI_lo_hpd_hi = hl[2],
             PI_hi_postmean = mean(hi), PI_hi_hpd_lo = hh[1], PI_hi_hpd_hi = hh[2],
             PI_pred_lo = unname(quantile(th, 0.025)), PI_pred_hi = unname(quantile(th, 0.975)),
             PI_1.96tau_lo = NA, PI_1.96tau_hi = NA, note = extra)
}
set.seed(20261024)
m2 <- MCMCglmm(Percent.Change ~ 1, random = ~PaperID, data = d, mev = d$v,
               prior = list(R = list(V = 1, nu = 0.002), G = list(G1 = list(V = 1, nu = 0.002))),
               nitt = 100000, burnin = 10000, thin = 45, verbose = FALSE)
b <- as.numeric(m2$Sol[, 1]); vp <- as.numeric(m2$VCV[, "PaperID"]); vu <- as.numeric(m2$VCV[, "units"])
res <- list(pi_rows(b, vp, vu, "MCMC m2 (E3 refit: nitt 1e5, burnin 1e4, thin 45, seed 20261024)", nrow(d),
                    sprintf("ESS b0 %.0f, V_paper %.0f, V_units %.0f; DIC %.1f; mev column excluded", effectiveSize(as.mcmc(b)), effectiveSize(as.mcmc(vp)), effectiveSize(as.mcmc(vu)), m2$DIC)))
save(m2, file = "tmp/e3_m2_locise.rda")
if (file.exists("tmp/primary_final_samples.rda")) {
  e <- new.env(); load("tmp/primary_final_samples.rda", envir = e)
  s <- e$samples[["piHe m2_pweak"]]
  if (!is.null(s)) {
    res[[2]] <- pi_rows(as.numeric(s$Sol[, 1]), as.numeric(s$VCV[, "PaperID"]), as.numeric(s$VCV[, "units"]),
                        "MCMC m2 (E2 final chain: 2 x nitt 2.5e5, burnin 5e4, thin 100; tmp/primary_final_samples.rda)", s$N,
                        paste("VCV columns:", paste(colnames(s$VCV), collapse = ", ")))
  }
}

## ---------- (ii) DerSimonian-Laird ----------
dl <- function(y, v, label) {
  w <- 1 / v; k <- length(y); fe <- sum(w * y) / sum(w); Q <- sum(w * (y - fe)^2)
  C <- sum(w) - sum(w^2) / sum(w); tau2 <- max(0, (Q - (k - 1)) / C); I2 <- max(0, (Q - (k - 1)) / Q)
  wr <- 1 / (v + tau2); mu <- sum(wr * y) / sum(wr); se <- sqrt(1 / sum(wr)); tq <- qt(0.975, k - 2)
  data.frame(method = "DerSimonian-Laird (observation level)", set = "clean pi/He", stratum = label, k = k,
             n_papers = length(unique(d$PaperID[match(names(y), rownames(d))])),
             mean = mu, mean_lo = mu - 1.96 * se, mean_hi = mu + 1.96 * se, pMCMC = NA,
             V_paper = NA, V_units = NA, tau = sqrt(tau2), tau_post_mean = NA, tau_lo = NA, tau_hi = NA,
             tau2 = tau2, I2 = I2, Q = Q, s2_typical = (k - 1) * sum(w) / (sum(w)^2 - sum(w^2)),
             PI_lo = mu - tq * sqrt(tau2 + se^2), PI_hi = mu + tq * sqrt(tau2 + se^2),
             PI_lo_postmean = NA, PI_lo_hpd_lo = NA, PI_lo_hpd_hi = NA, PI_hi_postmean = NA, PI_hi_hpd_lo = NA, PI_hi_hpd_hi = NA,
             PI_pred_lo = NA, PI_pred_hi = NA, PI_1.96tau_lo = mu - 1.96 * sqrt(tau2), PI_1.96tau_hi = mu + 1.96 * sqrt(tau2),
             note = sprintf("FE mean %.3f; PI uses t(k-2) and SE(mu)", fe))
}
y <- setNames(d$Percent.Change, rownames(d)); v <- d$v
res[[length(res) + 1]] <- dl(y, v, "all")
st <- cut(d$Gen.interval, c(-Inf, 1, 2, 10, Inf), labels = c("<=1 gen", "1-2 gen", "2-10 gen", ">10 gen"))
for (lv in levels(st)) { i <- which(st == lv); res[[length(res) + 1]] <- dl(y[i], v[i], lv) }
# sensitivity: same strata, |%| < 200 (four observations above 200% in the full set)
tr <- abs(d$Percent.Change) < 200
res[[length(res) + 1]] <- transform(dl(y[tr], v[tr], "all, |%|<200"))
for (lv in levels(st)) { i <- which(st == lv & tr); res[[length(res) + 1]] <- dl(y[i], v[i], paste0(lv, ", |%|<200")) }
out <- do.call(rbind, res); rownames(out) <- NULL
write.csv(out, "tmp/e3_heterogeneity.csv", row.names = FALSE)
print(out[, c("method", "stratum", "k", "mean", "mean_lo", "mean_hi", "tau", "I2", "PI_lo", "PI_hi", "PI_pred_lo", "PI_pred_hi", "PI_1.96tau_lo", "PI_1.96tau_hi")], digits = 3)
print(out[1:2, c("V_paper", "V_units", "tau_lo", "tau_hi", "PI_lo_postmean", "PI_lo_hpd_lo", "PI_lo_hpd_hi", "PI_hi_postmean", "PI_hi_hpd_lo", "PI_hi_hpd_hi", "note")], digits = 3)
cat("minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), "\n")
