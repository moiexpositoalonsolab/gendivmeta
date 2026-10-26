## 14_isoline_summary_locise.R (E0): iso-line summary for 14_mcmc_isoline_clean_locise.R, % outcome only
## (the copy's last step failed because the disabled g columns are NA). Reads tmp/mcmc_isoline_clean_v2_locise.csv.
## Observed references: -1.40 (old headline), the 901-row loci-based refit (OBS901, from the 14_ log), and -1.544 (916-row m2_pweak, loci-based).
args <- commandArgs(TRUE); OBS901 <- as.numeric(args[1])
REF_NEW <- as.numeric(Sys.getenv("REF_NEW", "-1.544"))   # E6 (2026-10-25): current primary estimate (tmp/primary_final.csv m2_pweak), passed by the caller
s <- read.csv("tmp/mcmc_isoline_clean_v2_locise.csv")
iso <- function(x, y, ref) { o <- order(x); x <- x[o]; y <- y[o]
  if (y[1] <= ref) return(x[1]); i <- which(y <= ref)[1]; if (is.na(i)) return(NA_real_)
  x[i-1] + (ref - y[i-1])*(x[i] - x[i-1])/(y[i] - y[i-1]) }
out <- do.call(rbind, lapply(sort(unique(s$Ne_anc)), function(ne) { z <- s[s$Ne_anc == ne, ]
  data.frame(Ne_anc = ne, decline_at_pct_m1.40 = iso(z$decline_pct, z$pct_intercept_mean, -1.40),
             obs_pct_mcmc_901 = OBS901, decline_at_obs_pct_901 = iso(z$decline_pct, z$pct_intercept_mean, OBS901),
             decline_at_pct_m1.544 = iso(z$decline_pct, z$pct_intercept_mean, -1.544),
             ref_new = REF_NEW, decline_at_pct_newref = iso(z$decline_pct, z$pct_intercept_mean, REF_NEW),
             pct_at_max_decline = z$pct_intercept_mean[which.max(z$decline_pct)],
             pct_at_50 = z$pct_intercept_mean[z$decline_pct == 50], pct_stable = z$pct_intercept_mean[z$decline_pct == 0]) }))
write.csv(out, "tmp/mcmc_isoline_clean_v2_summary_locise.csv", row.names = FALSE); print(out, digits = 3)
