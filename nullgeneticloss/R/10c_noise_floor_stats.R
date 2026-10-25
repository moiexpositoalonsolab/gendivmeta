## 10c_noise_floor_stats.R
## Recompute the empirical "noise floor" statistic (IQR of observed % change in
## rows spanning few generations vs. all rows) across subsets, thresholds and
## marker types. Companion to 10b_row_level_inversion_sensitivity.R.
## (F9 agent, 2026-10-24.) Run from nullgeneticloss/:  Rscript R/10c_noise_floor_stats.R
## Output: tmp/noise_floor_stats.csv

suppressPackageStartupMessages(library(dplyr))
DATA  <- file.path("..", "Supporting Data 3 (systematic review dataset)- Final Dataset.csv")
PICI  <- file.path("..", "tmp", "dfpici.csv")

d <- read.csv(DATA, check.names = TRUE, stringsAsFactors = FALSE)
for (col in c("Early.Diversity","Recent.Diversity","Gen.interval"))
  d[[col]] <- suppressWarnings(as.numeric(d[[col]]))
d$pct <- 100 * (d$Recent.Diversity - d$Early.Diversity) / d$Early.Diversity
d$micro <- ifelse(d$Marker.Type.Grouped == "Microsatellite", "Microsatellite", "Other markers")
d <- d %>% filter(is.finite(pct), is.finite(Gen.interval))

p <- read.csv(PICI, stringsAsFactors = FALSE)
p <- p %>% filter(is.finite(Percent.Change), is.finite(Gen.interval)) %>%
  transmute(pct = Percent.Change, Gen.interval,
            micro = ifelse(grepl("^Microsat", Marker.Type), "Microsatellite", "Other markers"))

subsets <- list(
  "G1+G2 (resultsNew N4)"            = d %>% filter(Diversity.Type.Group %in% c("Group1","Group2")),
  "G1 only (A, AR counts)"           = d %>% filter(Diversity.Type.Group == "Group1"),
  "G2 only (He/pi/h etc.)"           = d %>% filter(Diversity.Type.Group == "Group2"),
  "G2 He+pi+h only"                  = d %>% filter(Diversity.Type %in% c("He","pi","h")),
  "All groups |pct|<200 (script 10)" = d %>% filter(abs(pct) < 200),
  "All groups |pct|<200, excl. G4 Ne"= d %>% filter(abs(pct) < 200, Diversity.Type.Group != "Group4"),
  "dfpici clean pi/He"               = p)

thr <- c(0.5, 1, 2)
rows <- list()
for (nm in names(subsets)) {
  s <- subsets[[nm]]
  for (mk in c("All markers", "Microsatellite", "Other markers")) {
    ss <- if (mk == "All markers") s else s[s$micro == mk, ]
    if (nrow(ss) < 5) next
    for (t in thr) {
      lo <- ss$pct[ss$Gen.interval <= t]; hi <- ss$pct[ss$Gen.interval > t]
      rows[[length(rows)+1]] <- data.frame(
        subset = nm, marker = mk, gen_threshold = t,
        n_all = nrow(ss), iqr_all = IQR(ss$pct), mad_all = mad(ss$pct),
        n_le = length(lo), iqr_le = if (length(lo) >= 5) IQR(lo) else NA,
        mad_le = if (length(lo) >= 5) mad(lo) else NA,
        median_le = if (length(lo) >= 5) median(lo) else NA,
        n_gt = length(hi), iqr_gt = if (length(hi) >= 5) IQR(hi) else NA,
        tech_sd_iqr = if (length(lo) >= 5) IQR(lo)/1.349 else NA,
        ratio_le_over_all = if (length(lo) >= 5) IQR(lo)/IQR(ss$pct) else NA)
    }
  }
}
out <- do.call(rbind, rows)
write.csv(out, "tmp/noise_floor_stats.csv", row.names = FALSE)
options(width = 200)
print(out %>% mutate(across(where(is.numeric), ~round(.x, 2))), row.names = FALSE)

## Bootstrap CI for the headline comparison (G1+G2, <=1 gen) and dfpici, and
## trend of IQR with generation bins
set.seed(1)
bootci <- function(x, B = 2000) quantile(replicate(B, IQR(sample(x, replace = TRUE))), c(.025,.975))
for (nm in c("G1+G2 (resultsNew N4)", "G2 only (He/pi/h etc.)", "dfpici clean pi/He")) {
  s <- subsets[[nm]]
  cat(sprintf("\n%s: IQR<=1gen %.2f [%.2f, %.2f]  IQR>1gen %.2f [%.2f, %.2f]  all %.2f\n", nm,
      IQR(s$pct[s$Gen.interval<=1]), bootci(s$pct[s$Gen.interval<=1])[1], bootci(s$pct[s$Gen.interval<=1])[2],
      IQR(s$pct[s$Gen.interval>1]),  bootci(s$pct[s$Gen.interval>1])[1],  bootci(s$pct[s$Gen.interval>1])[2],
      IQR(s$pct)))
  s$bin <- cut(s$Gen.interval, c(-Inf, .5, 1, 2, 5, 10, Inf))
  print(s %>% group_by(bin) %>% summarise(n = n(), IQR = round(IQR(pct),2), median = round(median(pct),2)), n = 10)
}
