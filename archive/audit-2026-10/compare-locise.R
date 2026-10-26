## compare-locise.R (E0, 2026-10-25): OLD (individuals SE) vs NEW (loci-based SE) for every %-scale output
## that exists in both versions. Prints tables; writes tmp/locise_old_vs_new_*.csv.
suppressPackageStartupMessages(library(dplyr)); options(width = 220)
ex <- function(f) file.exists(f)
## 32-model ensembles
for (p in list(c("tmp/metareg_model_results.csv", "tmp/metareg_model_results_locise.csv", "pi"),
               c("tmp/metareg_model_results_m.csv", "tmp/metareg_model_results_m_locise.csv", "m"),
               c("tmp/metareg_model_results_deltaSE.csv", "tmp/metareg_model_results_deltaSE_locise.csv", "pi_delta"),
               c("tmp/metareg_model_results_deltaSE_m.csv", "tmp/metareg_model_results_deltaSE_m_locise.csv", "m_delta"))) {
  if (!ex(p[1]) || !ex(p[2])) { cat("missing", p[2], "\n"); next }
  o <- read.csv(p[1]); n <- read.csv(p[2])
  m <- merge(o[, c("label","center","hpi_lower","hpi_upper","significant")], n[, c("label","center","hpi_lower","hpi_upper","significant")], by = "label", suffixes = c(".old",".new"))
  m <- m[match(load_order <- o$label[order(o$label)], m$label), ]
  cat(sprintf("\n== %s: %d/%d models | significant old %d (neg %d, pos %d) -> new %d (neg %d, pos %d)\n", p[3], nrow(n), nrow(o),
      sum(m$significant.old), sum(m$significant.old & m$center.old < 0), sum(m$significant.old & m$center.old > 0),
      sum(m$significant.new), sum(m$significant.new & m$center.new < 0), sum(m$significant.new & m$center.new > 0)))
  print(m, digits = 3, row.names = FALSE); write.csv(m, sprintf("tmp/locise_old_vs_new_ensemble_%s.csv", p[3]), row.names = FALSE)
}
## ablation
for (f in c("pctchange_by_subset", "pctchange_by_generation_piHe", "pctchange_by_generation_ARA")) {
  fo <- file.path("tmp/ablation", paste0(f, ".csv")); fn <- file.path("tmp/ablation", paste0(f, "_locise.csv"))
  if (!ex(fn)) { cat("missing", fn, "\n"); next }
  o <- read.csv(fo); n <- read.csv(fn); cols <- c("label","N","arith_mean_pct","wt_mean_pct","wt_lower_pct","wt_upper_pct","mcmc_mean_pct","mcmc_lower_pct","mcmc_upper_pct","mcmc_pMCMC")
  m <- cbind(o[, cols], n[, cols[-1]]); names(m) <- c("label", paste0(cols[-1], ".old"), paste0(cols[-1], ".new"))
  stopifnot(all(o$label == n$label)); cat("\n==", f, "\n"); print(m, digits = 3, row.names = FALSE)
  write.csv(m, sprintf("tmp/locise_old_vs_new_%s.csv", f), row.names = FALSE)
}
## log-t
for (s in c("piHe","ARA","all")) {
  fo <- sprintf("tmp/metareg_model_results_logt_pct_%s.csv", s); fn <- sprintf("tmp/metareg_model_results_logt_pct_%s_locise.csv", s)
  if (!ex(fn)) { cat("missing", fn, "\n"); next }
  o <- read.csv(fo); n <- read.csv(fn); k <- c("prior","spec")
  m <- merge(o[, c(k,"N","DIC","intercept","int_lo","int_hi","slope","slope_lo","slope_hi","slope_pMCMC")], n[, c(k,"N","DIC","intercept","int_lo","int_hi","slope","slope_lo","slope_hi","slope_pMCMC")], by = k, suffixes = c(".old",".new"))
  cat("\n== log-t", s, "\n"); print(m, digits = 3, row.names = FALSE); write.csv(m, sprintf("tmp/locise_old_vs_new_logt_%s.csv", s), row.names = FALSE)
}
## Rmd inline
if (ex("tmp/rmd_inline_pct_locise.csv")) { r <- read.csv("tmp/rmd_inline_pct_locise.csv"); cat("\n== Rmd inline (both conventions refitted, same seeds)\n"); print(r, digits = 3, row.names = FALSE) }
