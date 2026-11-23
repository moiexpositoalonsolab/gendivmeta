## model-mcmc-pct_locise.R  (side task E0, 2026-10-25)
## The percent-change parts of model-mcmc.R (and model-mcmc-deltaSE.R) refitted on the loci-based SE
## (tmp/dfpici_locise.csv / tmp/dfmci_locise.csv). Same 32 designs (load_mcmc_model_designs), same
## nitt = 100000 (MCMCglmm default burnin 3000, thin 10). Seed 20261024 + model index (chunk-independent).
## Usage: Rscript model-mcmc-pct_locise.R <pi|m> <SE.Percent.Change|SE.Percent.Change.delta> <chunk k> <K>
##        Rscript model-mcmc-pct_locise.R combine
suppressPackageStartupMessages({library(dplyr); library(purrr); library(tidyr); library(MCMCglmm)})
source("functions-gendivmeta.R")
args <- commandArgs(TRUE)
prior_str_fun <- function(p) { if (is.null(p)) return("none"); comp <- c()
  if (!is.null(p$R)) comp <- c(comp, paste0("R(nu=", p$R$nu, ")"))
  if (!is.null(p$G)) comp <- c(comp, paste0(names(p$G), "(nu=", sapply(p$G, `[[`, "nu"), ")"))
  paste(comp, collapse = "; ") }
if (args[1] == "combine") {
  map_out <- list(
    "pi_SE.Percent.Change" = "tmp/metareg_model_results_locise.csv",
    "m_SE.Percent.Change"  = "tmp/metareg_model_results_m_locise.csv",
    "pi_SE.Percent.Change.delta" = "tmp/metareg_model_results_deltaSE_locise.csv",
    "m_SE.Percent.Change.delta"  = "tmp/metareg_model_results_deltaSE_m_locise.csv")
  for (k in names(map_out)) {
    f <- list.files("tmp/locise_parts", pattern = paste0("^mm_", gsub(".", "\\.", k, fixed = TRUE), "_chunk"), full.names = TRUE)
    if (!length(f)) next
    r <- bind_rows(lapply(f, read.csv)) %>% arrange(DIC)
    cat(k, ":", nrow(r), "models\n"); write.csv(r, map_out[[k]])
  }
  quit("no")
}
set_name <- args[1]; secol <- args[2]; k <- as.integer(args[3]); K <- as.integer(args[4])
dat <- read.csv(if (set_name == "pi") "tmp/dfpici_locise.csv" else "tmp/dfmci_locise.csv")
specs <- load_mcmc_model_designs()
idx <- which((seq_len(nrow(specs)) - 1) %% K == (k - 1))
out <- file.path("tmp/locise_parts", sprintf("mm_%s_%s_chunk%d.csv", set_name, secol, k))
res <- list()
for (i in idx) {
  t0 <- Sys.time(); set.seed(20261024 + i)
  m <- metamcmc(dat, variable = "Percent.Change", se = secol, fixed_effects = specs$fixed_effects[[i]],
                random_effects = specs$random_effects[[i]], prior = specs$prior[[i]], nitt = 100000)
  p <- posteriormcmc(m)
  res[[length(res) + 1]] <- data.frame(label = specs$label[i],
    fixed_str = if (is.null(specs$fixed_effects[[i]])) "none" else as.character(specs$fixed_effects[[i]]),
    random_str = if (is.null(specs$random_effects[[i]])) "none" else paste(specs$random_effects[[i]], collapse = " + "),
    prior_str = prior_str_fun(specs$prior[[i]]), DIC = p$DIC, center = p$center, se = p$se,
    hpi_lower = p$hpi_lower, hpi_upper = p$hpi_upper, hpi_half_width = p$hpi_half_width,
    significant = p$hpi_lower > 0 | p$hpi_upper < 0, summary_string = p$summary_string, N = nrow(m$X))
  write.csv(bind_rows(res), out, row.names = FALSE)
  cat(sprintf("%s %s model %d %s: %.2f [%.2f, %.2f] (%.1f min)\n", set_name, secol, i, specs$label[i], p$center, p$hpi_lower, p$hpi_upper,
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
