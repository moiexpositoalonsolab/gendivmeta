## rmd-inline-pct_locise_nloci.R (E0, 2026-10-25): sensitivity of the headline % numbers to WHICH loci count is used
## in the loci-based SE: (A) Shaw's ES.t.N (the _locise default, R1); (B) N.Loci with Error.Type rules (B2's se_loc;
## CL rows dropped as in B2); (C) = A without observation 3312 (He, N.Loci 593 but ES.N 4, the row that dominates (B)).
## Output: tmp/rmd_inline_pct_locise_nloci.csv
suppressPackageStartupMessages({library(MCMCglmm)}); source("functions-gendivmeta.R")
d <- read.csv("Supporting Data 3 (systematic review dataset)- Final Dataset.csv", check.names = TRUE, stringsAsFactors = FALSE)
num <- function(x) suppressWarnings(as.numeric(x))
se_b2 <- function(e, L, t) ifelse(t == "SD", e / sqrt(L), ifelse(t == "SE", e, NA))
prior <- list(R = list(V = 1, nu = 0.002), G = list(G1 = list(V = 1, nu = 0.002)))
out <- list()
for (f in c("tmp/dfpici_locise.csv", "tmp/dfmci_locise.csv")) {
  n <- read.csv(f); r <- d[n$observation, ]; L <- num(r$N.Loci)
  n$se_nloci <- 100 * sqrt(se_b2(num(r$Early.Error), L, r$Error.Type)^2 + se_b2(num(r$Recent.Error), L, r$Error.Type)^2) / r$Early.Diversity
  for (v in c("A_ES.N", "B_N.Loci", "C_ES.N_minus_obs3312")) {
    s <- if (v == "B_N.Loci") n$se_nloci else n$SE.Percent.Change
    keep <- is.finite(n$Percent.Change) & is.finite(s) & s > 0 & (v != "C_ES.N_minus_obs3312" | n$observation != 3312)
    x <- n[keep, ]; x$v <- s[keep]^2; mz <- metaztest(x$Percent.Change, sqrt(x$v))
    set.seed(20261024)
    m <- MCMCglmm(Percent.Change ~ 1, random = ~PaperID, data = x, mev = x$v, prior = prior, verbose = FALSE, nitt = 110000, burnin = 10000, thin = 100)
    p <- posteriormcmc(m)
    out[[length(out) + 1]] <- data.frame(subset = f, variant = v, N = nrow(x), median_SE = median(sqrt(x$v)), wmean = mz$Weighted_mean,
      wmean_lo = mz$CI_lower, wmean_hi = mz$CI_upper, wmean_p = mz$p, mcmc = p$center, mcmc_lo = p$hpi_lower, mcmc_hi = p$hpi_upper,
      pMCMC = summary(m)$solutions[1, "pMCMC"])
  }
}
o <- do.call(rbind, out); write.csv(o, "tmp/rmd_inline_pct_locise_nloci.csv", row.names = FALSE); print(o, digits = 3)
