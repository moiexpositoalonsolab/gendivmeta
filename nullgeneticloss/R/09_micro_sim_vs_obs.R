## 09_micro_sim_vs_obs.R
## Per-row correlation between SMM-simulated and observed % change, per grid
## cell (Ne_anc x change_c), with the spread of each. SMM analogue of the old
## sim_vs_obs_correlation.csv (sequence model), for Section N4 of resultsNew.Rmd.
##
## Each rep is a single noisy realization per row, so r is computed within rep
## and averaged across reps; sd_sim pools all realizations (the per-row spread
## the SMM model actually predicts).
## Run from nullgeneticloss/ root:  Rscript R/09_micro_sim_vs_obs.R

suppressPackageStartupMessages({ library(dplyr) })

DATA <- file.path("..", "Supporting Data 3 (systematic review dataset)- Final Dataset.csv")

d <- read.csv(DATA, check.names = TRUE, stringsAsFactors = FALSE)
d$E <- suppressWarnings(as.numeric(d$Early.Diversity))
d$R <- suppressWarnings(as.numeric(d$Recent.Diversity))
d$obs_pct <- 100 * (d$R - d$E) / d$E
obs <- d %>% filter(is.finite(obs_pct)) %>% select(RowID, obs_pct)

sim_files <- list.files("tmp", pattern = "^micro_sweep_Ne.*\\.csv$", full.names = TRUE)
stopifnot(length(sim_files) > 0)
sim <- do.call(rbind, lapply(sim_files, read.csv, stringsAsFactors = FALSE))
sim <- sim %>% filter(is.finite(pct_change_sim)) %>% inner_join(obs, by = "RowID")

## trim the same extreme tail in both (matches the |pct|<200 trimming used in 08)
sim <- sim %>% filter(abs(pct_change_sim) < 200, abs(obs_pct) < 200)

## r within each rep (one realization per row), then averaged across reps
r_rep <- sim %>%
  group_by(Ne_anc, change_c, rep) %>%
  summarise(r = suppressWarnings(cor(pct_change_sim, obs_pct)), .groups = "drop")

cr <- sim %>%
  group_by(Ne_anc, change_c) %>%
  summarise(
    n_rows  = n_distinct(RowID),
    n_reps  = n_distinct(rep),
    sd_sim  = sd(pct_change_sim),
    sd_obs  = sd(obs_pct[!duplicated(RowID)]),
    iqr_sim = IQR(pct_change_sim),
    iqr_obs = IQR(obs_pct[!duplicated(RowID)]),
    .groups = "drop") %>%
  left_join(r_rep %>% group_by(Ne_anc, change_c) %>%
              summarise(r_pearson = mean(r, na.rm = TRUE), .groups = "drop"),
            by = c("Ne_anc", "change_c")) %>%
  relocate(r_pearson, .after = n_reps) %>%
  arrange(Ne_anc, desc(change_c))

print(as.data.frame(cr), digits = 3)
write.csv(cr, "tmp/micro_sim_vs_obs_correlation.csv", row.names = FALSE)
cat("\nWrote tmp/micro_sim_vs_obs_correlation.csv\n")
