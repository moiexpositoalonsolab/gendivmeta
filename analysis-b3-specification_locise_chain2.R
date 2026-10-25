# analysis-b3-specification_locise_chain2.R  (side task E3, 2026-10-25)
# Monte Carlo check of tmp/b3_lnRR_species_locise.csv: independent longer chains (nitt 250,000, burnin 50,000, thin 100; 2,000 samples)
# with seed 20261025 + spec index for L18 (lnRR | PaperID + species, PX), L02 (lnRR | PaperID, weak) and P03 (% | PaperID + species, PX).
# Output: tmp/b3_lnRR_species_locise_chain2.csv
suppressPackageStartupMessages({library(MCMCglmm); library(parallel); library(coda)})
setwd("/Users/moisesexpositoalonso/Google Drive/masterprojects/extinction/Response-GenDivMetaAnalysis/gendivmeta")
t0 <- Sys.time()
d <- read.csv("tmp/dfpici_locise.csv"); d$PaperID <- factor(d$PaperID); d$Binomen.rotl <- factor(d$Binomen.rotl)
pxG <- function(k, aV) setNames(lapply(1:k, function(i) list(V = 1, nu = 1, alpha.mu = 0, alpha.V = aV)), paste0("G", 1:k))
specs <- list(
  list(id = "L18", y = "Log.Change", se = "SE.Log.Change", re = "PaperID + Binomen.rotl", pr = list(R = list(V = 1, nu = 0.002), G = pxG(2, 1))),
  list(id = "L02", y = "Log.Change", se = "SE.Log.Change", re = "PaperID", pr = list(R = list(V = 1, nu = 0.002), G = list(G1 = list(V = 1, nu = 0.002)))),
  list(id = "P03", y = "Percent.Change", se = "SE.Percent.Change", re = "PaperID + Binomen.rotl", pr = list(R = list(V = 1, nu = 0.002), G = pxG(2, 1000))))
res <- mclapply(seq_along(specs), function(i) {
  s <- specs[[i]]; set.seed(20261025 + i); x <- d; x$y <- x[[s$y]]; x$v <- x[[s$se]]^2; x <- x[is.finite(x$y) & is.finite(x$v) & x$v > 0, ]
  m <- MCMCglmm(y ~ 1, random = as.formula(paste("~", s$re)), data = x, mev = x$v, prior = s$pr, nitt = 250000, burnin = 50000, thin = 100, verbose = FALSE)
  b <- as.numeric(m$Sol[, 1]); h <- HPDinterval(as.mcmc(b)); tr <- function(z) if (s$y == "Log.Change") 100 * (exp(z) - 1) else z
  vc <- colMeans(m$VCV)
  data.frame(id = s$id, n = nrow(x), center = tr(mean(b)), lower = tr(h[1]), upper = tr(h[2]), pMCMC = 2 * min(mean(b < 0), mean(b > 0)),
             ESS = round(effectiveSize(as.mcmc(b))), V_paper = unname(vc["PaperID"]), V_species = if ("Binomen.rotl" %in% names(vc)) unname(vc["Binomen.rotl"]) else NA,
             V_units = unname(vc["units"]), geweke_z = unname(geweke.diag(as.mcmc(b))$z))
}, mc.cores = 3)
out <- do.call(rbind, res); write.csv(out, "tmp/b3_lnRR_species_locise_chain2.csv", row.names = FALSE); print(out, digits = 3)
cat("minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), "\n")
