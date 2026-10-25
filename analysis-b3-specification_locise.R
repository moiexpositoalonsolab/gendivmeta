# analysis-b3-specification_locise.R  (side task E3, 2026-10-25)
# Refit of the B3 log-response-ratio specifications under ruling R1 (loci-based SE: SE_t = ES.t.SD / sqrt(ES.t.N);
# E0's tmp/dfpici_locise.csv / tmp/dfmci_locise.csv, where SE.Log.Change = sqrt((SE_r/Recent)^2 + (SE_e/Early)^2) is
# already recomputed from the loci-based SEs by compute_diversity_change_locise()).
# Specs (same formulas and priors as analysis-b3-specification.R; only the SE and nitt change):
#   L18  lnRR ~ 1 | PaperID + species, parameter-expanded half-Cauchy (alpha.V = 1)    [= B3 S18, candidate pre-registered primary]
#   L09  lnRR ~ 1 | PaperID + species, weak IG prior (V = 1, nu = 0.002)               [= B3 S09]
#   L02  lnRR ~ 1 | PaperID, weak prior                                                 [plain lnRR + paper = lnRR m2_pweak]
#   L02px lnRR ~ 1 | PaperID, parameter-expanded (alpha.V = 1)
#   P01  %    ~ 1 | PaperID, weak prior                                                 [= m2 primary, B3 S01]
#   P02  %    ~ 1 | PaperID + species, weak prior                                       [= B3 S02]
#   P03  %    ~ 1 | PaperID + species, PX (alpha.V = 1000, scale 31.6)                  [= B3 S03]
#   A18, A02: AR/A versions of L18 and L02 (extra rows).
# nitt 100,000, burnin 10,000, thin 45 (2,000 samples). Seed 20261024 + spec index.
# Output: tmp/b3_lnRR_species_locise.csv (center = back-transformed posterior mean, 100*(exp(mean b)-1); HPD back-transformed;
#         also posterior mean of 100*(exp(b)-1); pMCMC; ESS; variance components; 95% prediction interval
#         b ± 1.96 sqrt(sum of variance components) from posterior means, back-transformed; OLD-SE values from tmp/b3_specification.csv).
suppressPackageStartupMessages({library(MCMCglmm); library(parallel); library(coda)})
setwd("/Users/moisesexpositoalonso/Google Drive/masterprojects/extinction/Response-GenDivMetaAnalysis/gendivmeta")
t0 <- Sys.time()
NITT <- 100000; BURN <- 10000; THIN <- 45
prep <- function(f) {
  d <- read.csv(f)
  d$PaperID <- factor(d$PaperID); d$Binomen.rotl <- factor(d$Binomen.rotl); d
}
pi <- prep("tmp/dfpici_locise.csv"); ar <- prep("tmp/dfmci_locise.csv")
weakG <- function(k) setNames(lapply(1:k, function(i) list(V = 1, nu = 0.002)), paste0("G", 1:k))
pxG <- function(k, aV) setNames(lapply(1:k, function(i) list(V = 1, nu = 1, alpha.mu = 0, alpha.V = aV)), paste0("G", 1:k))
pweak <- function(k) list(R = list(V = 1, nu = 0.002), G = weakG(k))
ppx <- function(k, aV) list(R = list(V = 1, nu = 0.002), G = pxG(k, aV))
specs <- list(
  list(id = "L18", data = "pi", y = "Log.Change", se = "SE.Log.Change", re = "PaperID + Binomen.rotl", pr = ppx(2, 1), old = "S18",
       desc = "lnRR ~1 | PaperID + species, parameter-expanded half-Cauchy (scale 1) [B3 S18]"),
  list(id = "L09", data = "pi", y = "Log.Change", se = "SE.Log.Change", re = "PaperID + Binomen.rotl", pr = pweak(2), old = "S09",
       desc = "lnRR ~1 | PaperID + species, weak prior [B3 S09]"),
  list(id = "L02", data = "pi", y = "Log.Change", se = "SE.Log.Change", re = "PaperID", pr = pweak(1), old = NA,
       desc = "lnRR ~1 | PaperID, weak prior [lnRR m2_pweak]"),
  list(id = "L02px", data = "pi", y = "Log.Change", se = "SE.Log.Change", re = "PaperID", pr = ppx(1, 1), old = NA,
       desc = "lnRR ~1 | PaperID, parameter-expanded half-Cauchy (scale 1)"),
  list(id = "P01", data = "pi", y = "Percent.Change", se = "SE.Percent.Change", re = "PaperID", pr = pweak(1), old = "S01",
       desc = "% ~1 | PaperID, weak prior [m2 primary, B3 S01]"),
  list(id = "P02", data = "pi", y = "Percent.Change", se = "SE.Percent.Change", re = "PaperID + Binomen.rotl", pr = pweak(2), old = "S02",
       desc = "% ~1 | PaperID + species, weak prior [B3 S02]"),
  list(id = "P03", data = "pi", y = "Percent.Change", se = "SE.Percent.Change", re = "PaperID + Binomen.rotl", pr = ppx(2, 1000), old = "S03",
       desc = "% ~1 | PaperID + species, parameter-expanded half-Cauchy (scale 31.6) [B3 S03]"),
  list(id = "A18", data = "ar", y = "Log.Change", se = "SE.Log.Change", re = "PaperID + Binomen.rotl", pr = ppx(2, 1), old = NA,
       desc = "AR/A lnRR ~1 | PaperID + species, parameter-expanded half-Cauchy (scale 1)"),
  list(id = "A02", data = "ar", y = "Log.Change", se = "SE.Log.Change", re = "PaperID", pr = pweak(1), old = NA,
       desc = "AR/A lnRR ~1 | PaperID, weak prior")
)
dl <- list(pi = pi, ar = ar)
fit1 <- function(i) {
  s <- specs[[i]]; t1 <- Sys.time()
  set.seed(20261024 + i)
  d <- dl[[s$data]]; d$y <- d[[s$y]]; d$v <- d[[s$se]]^2
  d <- d[is.finite(d$y) & is.finite(d$v) & d$v > 0, ]
  m <- MCMCglmm(fixed = y ~ 1, random = as.formula(paste("~", s$re)), data = d, mev = d$v, prior = s$pr,
                nitt = NITT, burnin = BURN, thin = THIN, verbose = FALSE)
  b <- as.numeric(m$Sol[, 1]); h <- HPDinterval(as.mcmc(b))
  back <- s$y == "Log.Change"; tr <- function(x) if (back) 100 * (exp(x) - 1) else x
  vc <- m$VCV; vcm <- colMeans(vc)
  # heterogeneity = PaperID (+ species) + units; the mev column "sqrt(mev):sqrt(mev).meta" is fixed at 1 and excluded
  vtot <- rowSums(vc[, intersect(colnames(vc), c("PaperID", "Binomen.rotl", "units")), drop = FALSE])
  # prediction interval for a new observation's true change (new paper, new species where applicable): b0 +- 1.96 sqrt(sum V)
  plo <- b - 1.96 * sqrt(vtot); phi <- b + 1.96 * sqrt(vtot)
  pp <- rnorm(length(b), b, sqrt(vtot))
  data.frame(id = s$id, subset = s$data, scale = s$y, model = s$desc, n = nrow(d), n_papers = nlevels(droplevels(d$PaperID)),
             center = tr(mean(b)), lower = tr(h[1]), upper = tr(h[2]), mean_backtransformed_draws = mean(tr(b)),
             pMCMC = 2 * min(mean(b < 0), mean(b > 0)), ESS_intercept = round(effectiveSize(as.mcmc(b))),
             DIC = m$DIC,
             V_paper = unname(vcm["PaperID"]), V_species = if ("Binomen.rotl" %in% names(vcm)) unname(vcm["Binomen.rotl"]) else NA,
             V_units = unname(vcm["units"]),
             ESS_V_paper = round(effectiveSize(vc[, "PaperID"])), ESS_V_units = round(effectiveSize(vc[, "units"])),
             tau_total = sqrt(mean(vtot)),
             PI_plugin_lo = tr(mean(b) - 1.96 * sqrt(mean(vtot))), PI_plugin_hi = tr(mean(b) + 1.96 * sqrt(mean(vtot))),
             PI_predictive_lo = tr(quantile(pp, 0.025)), PI_predictive_hi = tr(quantile(pp, 0.975)),
             old_spec = s$old, minutes = round(as.numeric(difftime(Sys.time(), t1, units = "mins")), 2))
}
res <- mclapply(seq_along(specs), function(i) tryCatch(fit1(i), error = function(e) data.frame(id = specs[[i]]$id, model = paste("FAILED:", conditionMessage(e)))),
                mc.cores = 4)
out <- do.call(rbind, res)
old <- read.csv("tmp/b3_specification.csv")
old$id <- sub(" .*", "", old$model)
mo <- match(out$old_spec, old$id)
out$old_center <- old$center[mo]; out$old_lower <- old$lower[mo]; out$old_upper <- old$upper[mo]; out$old_pMCMC <- old$pMCMC[mo]
out$old_n <- old$n[mo]
write.csv(out, "tmp/b3_lnRR_species_locise.csv", row.names = FALSE)
print(out[, c("id", "n", "center", "lower", "upper", "pMCMC", "ESS_intercept", "V_paper", "V_species", "V_units", "PI_plugin_lo", "PI_plugin_hi", "old_center", "old_lower", "old_upper", "minutes")], digits = 3)
cat("total minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), "\n")
