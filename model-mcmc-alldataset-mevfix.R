#!/usr/bin/env Rscript
# model-mcmc-alldataset-mevfix.R  (A5, 2026-10-24)
# Corrected copy of model-mcmc-alldataset.R (all Hedges' g).
# Shaw's HedgesG.err is the sampling VARIANCE of g (DECISIONS.md G1).
# HedgesG.se = sqrt(HedgesG.err) is passed as `se` to metamcmc(), which squares it,
# so MCMCglmm receives mev = HedgesG.err (the variance). nitt as in original (100000).
# Fits run in parallel (mclapply);
# each fit's summary is cached in tmp/mevfix_parts/ so partial results survive.
suppressMessages({library(dplyr); library(purrr); library(tidyr); library(MCMCglmm); library(parallel)})
source("functions-gendivmeta.R")

d <- read.csv("tmp/d.csv")
d$HedgesG.se <- sqrt(d$HedgesG.err)

iterations <- 100000
NCORES <- as.integer(Sys.getenv("MEVFIX_CORES", "3"))
dir.create("tmp/mevfix_parts", showWarnings = FALSE, recursive = TRUE)
model_specs <- load_mcmc_model_designs()

prior_to_str <- function(p) {
  if (is.null(p)) return("none")
  components <- c()
  if (!is.null(p$R)) components <- c(components, paste0("R(nu=", p$R$nu, ")"))
  if (!is.null(p$G)) {
    g_terms <- paste0(names(p$G), "(nu=", sapply(p$G, `[[`, "nu"), ")")
    components <- c(components, g_terms)
  }
  paste(components, collapse = "; ")
}

fit_one <- function(i, mydata, tag) {
  lab <- model_specs$label[i]
  f <- sprintf("tmp/mevfix_parts/%s_%s.rds", tag, lab)
  if (file.exists(f)) return(readRDS(f))
  set.seed(20261024)
  t0 <- Sys.time()
  mod <- metamcmc(mydata, variable = "HedgesG", se = "HedgesG.se",
                  fixed_effects = model_specs$fixed_effects[[i]],
                  random_effects = model_specs$random_effects[[i]],
                  prior = model_specs$prior[[i]], nitt = iterations)
  po <- posteriormcmc(mod)
  fe <- model_specs$fixed_effects[[i]]; re <- model_specs$random_effects[[i]]
  row <- data.frame(label = lab,
    fixed_str = if (is.null(fe)) "none" else as.character(fe),
    random_str = if (is.null(re)) "none" else paste(re, collapse = " + "),
    prior_str = prior_to_str(model_specs$prior[[i]]),
    DIC = po$DIC, center = po$center, se = po$se, hpi_lower = po$hpi_lower,
    hpi_upper = po$hpi_upper, hpi_half_width = po$hpi_half_width,
    significant = po$hpi_lower > 0 | po$hpi_upper < 0,
    summary_string = po$summary_string, stringsAsFactors = FALSE)
  saveRDS(row, f)
  cat(sprintf("[%s] %s done in %.1f min: %s\n", tag, lab, as.numeric(difftime(Sys.time(), t0, units = "mins")), po$summary_string))
  row
}

run_set <- function(mydata, tag, outfile) {
  res <- mclapply(seq_len(nrow(model_specs)), fit_one, mydata = mydata, tag = tag,
                  mc.cores = NCORES, mc.preschedule = FALSE)
  ok <- !sapply(res, inherits, "try-error")
  if (any(!ok)) print(res[!ok])
  model_results <- bind_rows(res[ok]) %>% arrange(DIC)
  write.csv(file = outfile, model_results)
  cat("Wrote", outfile, "\n")
}

#### Exactly Shaw (run first: key comparison with Shaw's -0.11 [-0.15, -0.07]) ####
set.seed(20261024)
mshaw <- metamcmc(d, variable = "HedgesG", se = "HedgesG.se",
                  fixed_effects = "Z.Gen.interval +Z.Year.Midpoint", random_effects = c("PaperID"))
print(summary(mshaw))
save(file = "tmp/mshaw_mevfix.rda", mshaw)

set.seed(20261024)
mshawnopim <- metamcmc(dplyr::filter(d, !(Diversity.Type %in% c("He","pi","A","AR"))),
                       variable = "HedgesG", se = "HedgesG.se",
                       fixed_effects = "Z.Gen.interval +Z.Year.Midpoint", random_effects = c("PaperID"))
print(summary(mshawnopim))
save(file = "tmp/mshawnopim_mevfix.rda", mshawnopim)

#####* Effect size all dataset, 32-model ensemble ####
run_set(d, "hedge_alldata", "tmp/metareg_model_results_hedge_alldata_mevfix.csv")
cat("Done\n")
