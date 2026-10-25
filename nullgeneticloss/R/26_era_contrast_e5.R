## E5 (2026-10-25): within-era between-stratum contrast of the calibrated tail asymmetry.
## Reuses the per-row output of 22_calibrated_tails.R (tmp/calibrated_tails.csv: flags below5_cal/above95_cal at k = 1.64)
## and the first-sample year of Supporting Data 3 (Early.Sampling.Year, joined by observation = row index, as in 24_).
## Contrast = (share below - share above) in studies spanning > 1 generation minus the same in studies spanning <= 1,
## within first samples from 1990 on, and within first samples before 1990; paper bootstrap (B = 2000), two-sided P.
set.seed(20261024); B <- 2000
ct <- read.csv("tmp/calibrated_tails.csv", stringsAsFactors = FALSE)
d <- read.csv("../Supporting Data 3 (systematic review dataset)- Final Dataset.csv", check.names = TRUE, stringsAsFactors = FALSE)
d$observation <- seq_len(nrow(d))
ct$Early.Sampling.Year <- as.numeric(d$Early.Sampling.Year[match(ct$observation, d$observation)])
stopifnot(all(is.finite(ct$Early.Sampling.Year)))
ct$era <- ifelse(ct$Early.Sampling.Year < 1990, "pre1990", "from1990"); ct$gt1 <- ct$Gen.interval > 1
asym <- function(s) 100 * (mean(s$below5_cal) - mean(s$above95_cal))
contrast <- function(s, era) { a <- s[s$era == era & s$gt1, ]; b <- s[s$era == era & !s$gt1, ]; if (nrow(a) < 5 || nrow(b) < 5) return(NA_real_); asym(a) - asym(b) }
papers <- unique(ct$PaperID); byp <- split(ct, ct$PaperID)
boot <- replicate(B, { s <- do.call(rbind, byp[sample(papers, length(papers), replace = TRUE)]); c(contrast(s, "from1990"), contrast(s, "pre1990")) })
pb <- function(v) { v <- v[is.finite(v)]; 2 * min(mean(v <= 0), mean(v >= 0)) }
out <- data.frame(era = c("from1990", "pre1990"),
  n_gt1 = c(sum(ct$era == "from1990" & ct$gt1), sum(ct$era == "pre1990" & ct$gt1)), n_le1 = c(sum(ct$era == "from1990" & !ct$gt1), sum(ct$era == "pre1990" & !ct$gt1)),
  asym_gt1 = c(asym(ct[ct$era == "from1990" & ct$gt1, ]), asym(ct[ct$era == "pre1990" & ct$gt1, ])), asym_le1 = c(asym(ct[ct$era == "from1990" & !ct$gt1, ]), asym(ct[ct$era == "pre1990" & !ct$gt1, ])),
  contrast = c(contrast(ct, "from1990"), contrast(ct, "pre1990")),
  boot_lo = c(quantile(boot[1, ], .025, na.rm = TRUE), quantile(boot[2, ], .025, na.rm = TRUE)), boot_hi = c(quantile(boot[1, ], .975, na.rm = TRUE), quantile(boot[2, ], .975, na.rm = TRUE)),
  p_boot = c(pb(boot[1, ]), pb(boot[2, ])), B = B, n_papers = length(papers), k = ct$k_used[1])
write.csv(out, "tmp/e5_era_within_contrast.csv", row.names = FALSE); print(out, digits = 3)
