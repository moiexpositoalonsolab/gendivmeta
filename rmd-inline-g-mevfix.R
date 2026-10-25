#!/usr/bin/env Rscript
# rmd-inline-g-mevfix.R (A5, 2026-10-24): corrected versions of the Hedges' g quantities
# computed inline in Response-GlobalMetaAnalysisGenetics.Rmd (chunks compute_CIs,
# meta_hedge, meta_m_hedge). HedgesG.err is the sampling VARIANCE (DECISIONS.md G1);
# SE = sqrt(HedgesG.err). Writes tmp/inline_g_mevfix.csv, tmp/bonferroni_mevfix.csv,
# tmp/mcmcg_mevfix.rda, tmp/mcmcgall_mevfix.rda, tmp/mmcmcg_mevfix.rda (objects keep old names).
suppressMessages({library(dplyr); library(MCMCglmm)})
source("Response-functions.R")
d <- read.csv("tmp/d.csv"); dfpici <- read.csv("tmp/dfpici.csv"); dfmci <- read.csv("tmp/dfmci.csv")
for (nm in c("d","dfpici","dfmci")) { x <- get(nm); x$HedgesG.se <- sqrt(x$HedgesG.err); assign(nm, x) }

rows <- list()
for (nm in c("dfpici","dfmci","d")) {
  x <- get(nm)
  o <- metaztest(x$HedgesG, x$HedgesG.err); n <- metaztest(x$HedgesG, x$HedgesG.se)
  rows[[nm]] <- data.frame(set = nm, N = sum(!is.na(x$HedgesG) & !is.na(x$HedgesG.err)),
    old_wmean = o$Weighted_mean, old_ci = o$CI_half_width, old_z = o$z, old_p = o$p,
    new_wmean = n$Weighted_mean, new_ci = n$CI_half_width, new_z = n$z, new_p = n$p)
}
inl <- bind_rows(rows); print(inl, digits = 4); write.csv(inl, "tmp/inline_g_mevfix.csv", row.names = FALSE)

bon <- list()
for (nm in c("dfpici","dfmci")) {
  x <- get(nm)
  for (v in c("old","new")) {
    se <- if (v == "old") x$HedgesG.err else x$HedgesG.se
    p <- compute_p_values(x$HedgesG, se)$p_value
    col <- x$Percent.Change / abs(x$Percent.Change) * as.numeric(p < 0.05 / nrow(x)); col[is.na(col)] <- 0
    nsig <- sum(col != 0); ndec <- sum(col == -1); ninc <- sum(col == 1)
    bt <- if (nsig > 0) binom.test(ndec, nsig)$p.value else NA
    bon[[paste(nm, v)]] <- data.frame(set = nm, version = v, N = nrow(x), n_sig = nsig, n_decline = ndec,
      n_increase = ninc, n_nonsig = nrow(x) - nsig, binom_p = bt, n_p05_uncorrected = sum(p < 0.05, na.rm = TRUE))
  }
}
bon <- bind_rows(bon); print(bon); write.csv(bon, "tmp/bonferroni_mevfix.csv", row.names = FALSE)

set.seed(20261024); mcmcgall <- metamcmc(d, variable = "HedgesG", se = "HedgesG.se")
save(file = "tmp/mcmcgall_mevfix.rda", mcmcgall); print(posteriormcmc(mcmcgall)$summary_string)
set.seed(20261024); mcmcg <- metamcmc(dfpici, variable = "HedgesG", se = "HedgesG.se")
save(file = "tmp/mcmcg_mevfix.rda", mcmcg); print(posteriormcmc(mcmcg)$summary_string)
set.seed(20261024); mmcmcg <- metamcmc(dfmci, variable = "HedgesG", se = "HedgesG.se")
save(file = "tmp/mmcmcg_mevfix.rda", mmcmcg); print(posteriormcmc(mmcmcg)$summary_string)
for (f in c("mcmcgall","mcmcg","mmcmcg")) { e <- new.env(); load(sprintf("tmp/%s.rda", f), envir = e)
  cat(f, "OLD:", posteriormcmc(get(f, e))$summary_string, "\n") }
