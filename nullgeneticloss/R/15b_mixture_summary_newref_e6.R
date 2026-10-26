## 15b_mixture_summary_newref_e6.R (E6, 2026-10-25): recompute the mixture iso-fractions at the current primary estimate
## (env REF_NEW, from tmp/primary_final.csv m2_pweak) from the cell-level means of 15_mixture_scenarios_locise.R
## (tmp/mixture_scenarios_v2_locise.csv), without re-running the MCMC fits. Overwrites tmp/mixture_scenarios_v2_summary_locise.csv
## keeping its columns (f_at_mcmc_m1.40 at the old -1.40 reference; f_at_mcmc_newref at REF_NEW) and adds ref_new.
suppressPackageStartupMessages(library(dplyr))
REF_PCT <- -1.40; REF_NEW <- as.numeric(Sys.getenv("REF_NEW", NA))
if (!is.finite(REF_NEW)) { pf <- read.csv("../tmp/primary_final.csv"); REF_NEW <- pf$mean[pf$set == "piHe" & pf$model == "m2_pweak" & pf$term == "(Intercept)"][1] }
cell <- read.csv("tmp/mixture_scenarios_v2_locise.csv")
iso <- function(x, y, ref) { o <- order(x); x <- x[o]; y <- y[o]; if (y[1] <= ref) return(x[1])
  i <- which(y <= ref)[1]; if (is.na(i)) return(NA_real_); x[i-1] + (ref - y[i-1])*(x[i] - x[i-1])/(y[i] - y[i-1]) }
summ <- cell %>% group_by(Ne_anc, collapse, rule) %>%
  summarise(f_max_tested = max(f_real_clean), f_at_mcmc_m1.40 = iso(f_real_clean, pct_mcmc_mean, REF_PCT), f_at_mcmc_newref = iso(f_real_clean, pct_mcmc_mean, REF_NEW),
            f_at_trimclean_m1.40 = iso(f_real_clean, pct_trim_clean_mean, REF_PCT), f_at_trimall_m1.40 = iso(f_real_all, pct_trim_all_mean, REF_PCT),
            mcmc_at_f0.05 = pct_mcmc_mean[which.min(abs(f - 0.05))], mcmc_at_f0.10 = pct_mcmc_mean[which.min(abs(f - 0.10))],
            mcmc_at_fmax = pct_mcmc_mean[which.max(f_real_clean)], ref_new = REF_NEW, .groups = "drop") %>% arrange(collapse, rule, Ne_anc)
write.csv(summ, "tmp/mixture_scenarios_v2_summary_locise.csv", row.names = FALSE); options(width = 200); print(as.data.frame(summ), digits = 3)
