#!/usr/bin/env Rscript
# analysis-filter-sensitivity_locise.R  (side task E3, 2026-10-25)
# Copy of analysis-filter-sensitivity.R (B1) with the loci-based SE of ruling R1: every variant's SEs come from
# compute_diversity_change_locise() (Response-functions-locise.R, E0): SE_t = ES.t.SD / sqrt(ES.t.N), fallback by Error.Type.
# Same filter variants, same estimators: arithmetic mean, trimmed mean (|%|<200), inverse-variance weighted mean,
# MCMCglmm intercept (m2-type: ~1, random = ~PaperID, weak prior V = 1, nu = 0.002, mev = SE^2).
# Changes vs the original: (1) SE convention (R1); (2) V10/V11 are now "L = N.Loci instead of Shaw's ES.N" (R2 rules with L = N.Loci;
# CL rows kept via parsed intervals), i.e. B2's N.Loci variant, instead of "SD/sqrt(N.Loci) for SD rows" against the individuals SE;
# (3) nitt 60,000, burnin 10,000, thin 25 (original 30,000/5,000/10); seed 20261024 + variant index; fits in parallel.
# The old (individuals-SE) values from tmp/filter_sensitivity.csv are merged as old_* columns by variant code.
# Output: tmp/filter_sensitivity_locise.csv
suppressPackageStartupMessages({library(dplyr); library(MCMCglmm); library(coda); library(parallel)})
setwd("/Users/moisesexpositoalonso/Google Drive/masterprojects/extinction/Response-GenDivMetaAnalysis/gendivmeta")
source("Response-functions.R"); source("Response-functions-locise.R")
t0 <- Sys.time()
d <- read.csv("Supporting Data 3 (systematic review dataset)- Final Dataset.csv") %>%
  mutate(Common.Name = ifelse(Common.Name == "maize", "Maize", Common.Name))
for (v in c("Early.Sample.N", "Recent.Sample.N", "Gen.interval", "Interval", "N.Loci")) d[[v]] <- suppressWarnings(as.numeric(d[[v]]))
d$observation <- 1:nrow(d)
# NB: Early.Error/Recent.Error are NOT coerced to numeric here (the original did), so that "lower;upper" CL strings reach the R2 parser.

base_filters <- function(x, method = TRUE, domestic = TRUE, nuclear = TRUE, extreme = TRUE) {
  if (method)   x <- x %>% filter(Statistical.Method == 2)
  if (domestic) x <- x %>% filter(is.na(Domestic.Pest.Pathogen.Status))
  if (nuclear)  x <- x %>% filter(Genome == "Nuclear")
  if (extreme)  x <- x %>% filter(is.na(Extreme.Value))
  x
}
build <- function(types, he_errfilter = TRUE, ...) {
  x <- d %>% filter(Diversity.Type %in% types)
  x <- base_filters(x, ...)
  if (he_errfilter && "He" %in% types) x <- x %>% filter(Diversity.Type != "He" | Error.Type %in% c("SD", "SE"))
  x
}
prep <- function(x, se_mode = c("ES", "nloci"), winsor = NA, drop200 = FALSE, se_lt5 = FALSE) {
  se_mode <- match.arg(se_mode)
  if (se_mode == "nloci") { x$ES.Early.SD <- NA; x$ES.Recent.SD <- NA; x$ES.Early.N <- x$N.Loci; x$ES.Recent.N <- x$N.Loci }
  ci <- compute_diversity_change_locise(x)
  ci$PaperID <- x$PaperID; ci$Gen.interval <- x$Gen.interval; ci$Error.Type <- x$Error.Type; ci$observation <- x$observation
  if (!is.na(winsor)) ci$Percent.Change <- pmax(pmin(ci$Percent.Change, winsor), -winsor)
  if (drop200) ci <- ci[is.finite(ci$Percent.Change) & abs(ci$Percent.Change) < 200, ]
  if (se_lt5)  ci <- ci[!is.na(ci$SE.Percent.Change) & ci$SE.Percent.Change < 5, ]
  ci
}
fit <- function(ci, label, seed, nitt = 60000, burnin = 10000, thin = 25) {
  t1 <- Sys.time()
  ok <- is.finite(ci$Percent.Change) & is.finite(ci$SE.Percent.Change) & ci$SE.Percent.Change > 0
  m  <- ci[ok, ]
  arith <- mean(ci$Percent.Change, na.rm = TRUE); trim <- mean(ci$Percent.Change[abs(ci$Percent.Change) < 200], na.rm = TRUE)
  w <- 1 / m$SE.Percent.Change^2; wmean <- sum(w * m$Percent.Change) / sum(w); wse <- sqrt(1 / sum(w))
  m$var <- m$SE.Percent.Change^2; m$y <- m$Percent.Change
  prior <- list(R = list(V = 1, nu = 0.002), G = list(G1 = list(V = 1, nu = 0.002)))
  set.seed(seed)
  mod <- MCMCglmm(y ~ 1, random = ~PaperID, data = m, mev = m$var, prior = prior, nitt = nitt, burnin = burnin, thin = thin, verbose = FALSE)
  b <- as.numeric(mod$Sol[, 1]); h <- HPDinterval(as.mcmc(b))
  data.frame(variant = label, n_rows = nrow(ci), n_mcmc = nrow(m), n_papers = length(unique(m$PaperID)),
             median_SE = round(median(m$SE.Percent.Change), 2),
             arith = round(arith, 2), trimmed = round(trim, 2), wmean = round(wmean, 2), wse = round(wse, 2),
             mcmc = round(mean(b), 2), lo = round(h[1], 2), hi = round(h[2], 2), pMCMC = signif(2 * min(mean(b < 0), mean(b > 0)), 2),
             ESS = round(effectiveSize(as.mcmc(b))), minutes = round(as.numeric(difftime(Sys.time(), t1, units = "mins")), 2),
             stringsAsFactors = FALSE)
}
base <- build(c("pi", "He")); basem <- build(c("AR", "A"), he_errfilter = FALSE)
V <- list(
  list("piHe V0 baseline (Rmd)", base),
  list("piHe V1 +domestic/pest/pathogen", build(c("pi", "He"), domestic = FALSE)),
  list("piHe V2 +non-nuclear genomes", build(c("pi", "He"), nuclear = FALSE)),
  list("piHe V3 +Statistical.Method 1/3", build(c("pi", "He"), method = FALSE)),
  list("piHe V4 +Extreme.Value rows", build(c("pi", "He"), extreme = FALSE)),
  list("piHe V5 He any Error.Type (95CL kept)", build(c("pi", "He"), he_errfilter = FALSE)),
  list("piHe V6 no filters (all pi/He rows)", build(c("pi", "He"), he_errfilter = FALSE, method = FALSE, domestic = FALSE, nuclear = FALSE, extreme = FALSE)),
  list("piHe V7 winsorised |%|<=100", base, winsor = 100),
  list("piHe V8 drop |%|>200", base, drop200 = TRUE),
  list("piHe V9 SE<5 subset (dfpicisubset)", base, se_lt5 = TRUE),
  list("piHe V10 L = N.Loci instead of ES.N (R2 rules)", base, se_mode = "nloci"),
  list("piHe V11 V10 + drop |%|>200", base, se_mode = "nloci", drop200 = TRUE),
  list("ARA V0 baseline (Rmd)", basem),
  list("ARA V1 +domestic/pest/pathogen", build(c("AR", "A"), he_errfilter = FALSE, domestic = FALSE)),
  list("ARA V2 +non-nuclear genomes", build(c("AR", "A"), he_errfilter = FALSE, nuclear = FALSE)),
  list("ARA V5s Error.Type in SD/SE only (symmetry with He)", basem %>% filter(Error.Type %in% c("SD", "SE"))),
  list("ARA V6 no filters", build(c("AR", "A"), he_errfilter = FALSE, method = FALSE, domestic = FALSE, nuclear = FALSE, extreme = FALSE)),
  list("ARA V7 winsorised |%|<=100", basem, winsor = 100),
  list("ARA V8 drop |%|>200", basem, drop200 = TRUE),
  list("ARA V10 L = N.Loci instead of ES.N (R2 rules)", basem, se_mode = "nloci"),
  list("ARA V12 rarefied AR only (no raw A)", basem %>% filter(Diversity.Type == "AR")),
  list("ARA V13 raw A only", basem %>% filter(Diversity.Type == "A"))
)
res <- mclapply(seq_along(V), function(i) {
  a <- V[[i]]; lab <- a[[1]]; x <- a[[2]]; extra <- a[-(1:2)]
  tryCatch(fit(do.call(prep, c(list(x), extra)), lab, seed = 20261024 + i),
           error = function(e) data.frame(variant = paste(lab, "FAILED:", conditionMessage(e))))
}, mc.cores = 4)
out <- bind_rows(res)
old <- read.csv("tmp/filter_sensitivity.csv")
code <- function(s) sub("^((piHe|ARA) V[0-9]+s?) .*$", "\\1", s)
mo <- match(code(out$variant), code(old$variant))
out$old_variant <- old$variant[mo]; out$old_n_mcmc <- old$n_mcmc[mo]; out$old_wmean <- old$wmean[mo]
out$old_mcmc <- old$mcmc[mo]; out$old_lo <- old$lo[mo]; out$old_hi <- old$hi[mo]; out$old_pMCMC <- old$pMCMC[mo]
write.csv(out, "tmp/filter_sensitivity_locise.csv", row.names = FALSE)
print(out[, c("variant", "n_mcmc", "median_SE", "wmean", "mcmc", "lo", "hi", "pMCMC", "ESS", "old_mcmc", "old_lo", "old_hi")], row.names = FALSE)
for (s in c("piHe", "ARA")) {
  o <- out[grepl(paste0("^", s), out$variant) & is.finite(out$mcmc), ]
  cat(sprintf("%s: MCMC range %.2f to %.2f over %d variants (%d significant at HPD excluding 0); old-SE range %.2f to %.2f\n", s,
              min(o$mcmc), max(o$mcmc), nrow(o), sum(o$hi < 0 | o$lo > 0), min(o$old_mcmc, na.rm = TRUE), max(o$old_mcmc, na.rm = TRUE)))
}
cat("minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), "\n")
