## rmd-inline-pct_locise.R  (side task E0, 2026-10-25)
## Rmd-internal %-change numbers (Text S2 "Calculate average change with different methods") under the
## loci-based SE (tmp/*_locise.csv), with the OLD (individuals) SE refitted alongside with the same seed:
##  - mcmcperc / mmcmcperc spec = metamcmc() defaults as cached (intercept-only, no random effect, weak R prior,
##    MCMCglmm default nitt 13000/burnin 3000/thin 10) -> "rmd_cached_spec"
##  - Shaw-style intercept-only + PaperID, weak prior, nitt 110000/burnin 10000/thin 100 (ablation spec) -> "paperid"
##  - all-data % model: same two specs on all rows of Supporting Data 3 (dp_locise.csv)
##  - inverse-variance weighted mean (metaztest), arithmetic mean, trimmed (|%|<200) mean, median SE, SE<5 subset model
## Output: tmp/rmd_inline_pct_locise.csv
suppressPackageStartupMessages({library(dplyr); library(MCMCglmm); library(coda)})
source("functions-gendivmeta.R")
pi <- read.csv("tmp/dfpici_locise.csv"); ar <- read.csv("tmp/dfmci_locise.csv"); dp <- read.csv("tmp/dp_locise.csv")
for (x in c("pi","ar","dp")) { z <- get(x); z$SE.old <- z$SE.Percent.Change.individuals; assign(x, z) }
sets <- list("clean pi/He" = pi, "clean AR/A" = ar, "all data" = dp)
shaw_prior <- list(R = list(V = 1, nu = 0.002), G = list(G1 = list(V = 1, nu = 0.002)))
res <- list()
add <- function(...) res[[length(res) + 1]] <<- data.frame(..., stringsAsFactors = FALSE)
for (sn in names(sets)) for (conv in c("locise", "individuals")) {
  df <- sets[[sn]]; secol <- if (conv == "locise") "SE.Percent.Change" else "SE.old"
  df <- df[is.finite(df$Percent.Change) & is.finite(df[[secol]]) & df[[secol]] > 0, ]
  mz <- metaztest(df$Percent.Change, df[[secol]])
  add(subset = sn, se_convention = conv, estimator = "inverse-variance weighted mean", N = nrow(df),
      estimate = mz$Weighted_mean, lo = mz$CI_lower, hi = mz$CI_upper, p = mz$p, median_SE_pct = median(df[[secol]]))
  add(subset = sn, se_convention = conv, estimator = "arithmetic mean (rows with finite SE)", N = nrow(df),
      estimate = mean(df$Percent.Change), lo = mean(df$Percent.Change) - 1.96 * sd(df$Percent.Change) / sqrt(nrow(df)),
      hi = mean(df$Percent.Change) + 1.96 * sd(df$Percent.Change) / sqrt(nrow(df)), p = NA, median_SE_pct = median(df[[secol]]))
  dt <- df[abs(df$Percent.Change) < 200, ]
  add(subset = sn, se_convention = conv, estimator = "trimmed arithmetic mean |%|<200", N = nrow(dt),
      estimate = mean(dt$Percent.Change), lo = NA, hi = NA, p = NA, median_SE_pct = median(dt[[secol]]))
  set.seed(20261024)
  m1 <- metamcmc(df, variable = "Percent.Change", se = secol)
  p1 <- posteriormcmc(m1); s1 <- summary(m1)$solutions
  add(subset = sn, se_convention = conv, estimator = "MCMCglmm rmd_cached_spec (no random, nitt 13000)", N = nrow(df),
      estimate = p1$center, lo = p1$hpi_lower, hi = p1$hpi_upper, p = s1[1, "pMCMC"], median_SE_pct = median(df[[secol]]))
  set.seed(20261024)
  df$var <- df[[secol]]^2; dfr <- df[!is.na(df$PaperID), ]
  m2 <- MCMCglmm(Percent.Change ~ 1, random = ~PaperID, data = dfr, mev = dfr$var, prior = shaw_prior, verbose = FALSE,
                 nitt = 110000, burnin = 10000, thin = 100)
  p2 <- posteriormcmc(m2); s2 <- summary(m2)$solutions
  add(subset = sn, se_convention = conv, estimator = "MCMCglmm intercept + PaperID, weak prior (nitt 110000)", N = nrow(dfr),
      estimate = p2$center, lo = p2$hpi_lower, hi = p2$hpi_upper, p = s2[1, "pMCMC"], median_SE_pct = median(dfr[[secol]]))
  if (sn != "all data") {
    sub <- df[df[[secol]] < 5, ]; set.seed(20261024)
    m3 <- metamcmc(sub, variable = "Percent.Change", se = secol); p3 <- posteriormcmc(m3)
    add(subset = sn, se_convention = conv, estimator = "SE<5% subset, MCMCglmm rmd_cached_spec (subsetmodel)", N = nrow(sub),
        estimate = p3$center, lo = p3$hpi_lower, hi = p3$hpi_upper, p = summary(m3)$solutions[1, "pMCMC"], median_SE_pct = median(sub[[secol]]))
    mzl <- metaztest(df$Log.Change, if (conv == "locise") df$SE.Log.Change else NA)
  }
  if (conv == "locise" && sn == "clean pi/He") { mcmcperc_locise <- m1; save(mcmcperc_locise, file = "tmp/mcmcperc_locise.rda") }
  if (conv == "locise" && sn == "clean AR/A")  { mmcmcperc_locise <- m1; save(mmcmcperc_locise, file = "tmp/mmcmcperc_locise.rda") }
  cat(sn, conv, "done\n")
}
out <- bind_rows(res); write.csv(out, "tmp/rmd_inline_pct_locise.csv", row.names = FALSE)
print(out, digits = 3)
