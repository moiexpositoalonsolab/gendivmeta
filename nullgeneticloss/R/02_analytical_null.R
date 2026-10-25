## 02_analytical_null.R
## For each Shaw row, compute expected Δπ and Δ allelic richness under
## three null/scenario classes:
##   (S0) STABLE: no decline, no drift change beyond mutation-drift balance.
##   (S1) DRIFT_ONLY: stable Ne, expected drift loss over t generations.
##   (S2) DECLINE_MEAN: realistic single decline scenario from Mualim 2026.
##   (S3) DECLINE_HET: each species draws scenario from IUCN/LPI distribution.
##
## Expected loss approximations (within-population):
##   - Drift-only π loss after t gen: 1 - (1 - 1/(2*Ne))^t
##   - Short-term π loss from area loss A under WFmoments (low-Fst):
##         pi_loss ≈ A * (1 - exp(-t/(2*Ne_new)))   [our crude transient]
##     We anchor magnitude to Mualim 2026:
##         50% area, Fst≈0, ~1 gen → 4.7% pi loss
##         50% area, Fst≈0.9, ~1 gen → 9% pi loss
##   - Allelic richness short-term: GDAR  M_loss = 1 - (1-A_loss)^z_GDAR
##         z_GDAR ≈ 0.03 (mean), range 0.0–0.45 (Mualim 2026)

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(tidyr)
})

set.seed(20260501)

PROJ <- here::here()   # repo root (run from inside the gendivmeta repo)
NGL  <- file.path(PROJ, "nullgeneticloss")
DATA <- file.path(PROJ, "Supporting Data 3 (systematic review dataset)- Final Dataset.csv")

d <- read.csv(DATA, check.names = TRUE, stringsAsFactors = FALSE)
for (col in c("Early.Sample.N", "Recent.Sample.N", "N.Loci", "N.bp",
              "Early.Ne", "Recent.Ne", "Early.Diversity", "Recent.Diversity",
              "Early.Error", "Recent.Error")) {
  if (col %in% names(d)) d[[col]] <- suppressWarnings(as.numeric(d[[col]]))
}

## ---- Theory inputs (from Mualim 2026 PNAS) ----
FST_MEAN     <- 0.27
FST_SD       <- 0.21
ZGDAR_MEAN   <- 0.03
ZGDAR_RANGE  <- c(0.00, 0.45)
ZMAR_MEAN    <- 0.30   # Exposito-Alonso 2022
AREA_LOSS_MEAN <- 0.50 # mean reduction across IUCN-listed species (Mualim 2026 used arithmetic of categories)

## ---- Per-row Ne assignment ----
## Use Early.Ne when available; else use median by Marker.Type or fallback.
Ne_global_median <- median(d$Early.Ne[d$Early.Ne > 0 & is.finite(d$Early.Ne)],
                           na.rm = TRUE)
cat(sprintf("Global median Ne (when reported): %.0f\n", Ne_global_median))

d$Ne_used <- ifelse(is.na(d$Early.Ne) | d$Early.Ne <= 0 | !is.finite(d$Early.Ne),
                    Ne_global_median, d$Early.Ne)
## Cap at 1e6 to avoid numerical issues in (1-1/(2Ne))^t
d$Ne_used <- pmin(d$Ne_used, 1e6)

## ---- Generation interval handling ----
d$t_gen <- d$Gen.interval
## Use 1 for missing (rare)
d$t_gen[is.na(d$t_gen) | d$t_gen <= 0] <- 1

## ---- Expected Δπ (proportional loss) under each scenario ----
## S1: drift only, stable Ne
expected_pi_drift <- function(Ne, t) {
  1 - (1 - 1/(2*Ne))^t
}

## S2: declines anchored to Mualim 2026.
## Key insight: π responds slowly. Use exponential transient toward new equilibrium.
## new equilibrium pi after area loss A and structure Fst:
##   pi_eq_new / pi_eq_old ≈ (1 - A) for unstructured (proportional to Ne)
##                       ≈ approaches faster for structured pops (Mualim Fig.3)
## time constant for approach: tau ≈ Ne_new / 2  (Mualim 2026 SI)
## So short-term loss after t gen:
##   pi_loss(t) = (1 - (1 - A_eff)) * (1 - exp(-t / (Ne_new/2)))
##             = A_eff * (1 - exp(-2 t / Ne_new))
## We calibrate A_eff so at A=0.5, Fst=0, t=1 → pi_loss = 0.047 (Mualim 2026)
## and at A=0.5, Fst=0.9, t=1 → pi_loss = 0.09 (Mualim 2026)
expected_pi_decline <- function(Ne, t, A_loss, Fst) {
  Ne_new <- Ne * (1 - A_loss)
  Ne_new <- pmax(Ne_new, 1)
  ## Effective long-term loss: scales with A_loss; structure boosts short-term
  ## Calibrate so A=0.5, Fst=0, t=1 → 0.047; A=0.5, Fst=0.9, t=1 → 0.09
  ## Use: pi_loss = A_loss * (1 + 1.8*Fst) * (1 - exp(-2 * t / Ne_new))
  ## At Ne=5000, t=1, A=0.5: Ne_new=2500, factor=(1-exp(-1/1250))≈8e-4
  ## That gives 0.5 * 1 * 8e-4 = 4e-4 -- too small.
  ## So Mualim 2026's 4.7% short-term loss must come from a faster process
  ## (sample-of-individuals effect, not mutation-drift transient).
  ## Use Mualim 2026 calibration directly:
  ##   pi_loss_short = A_loss * c_short(Fst), with c_short(0)=0.094, c_short(0.9)=0.18
  ##   (i.e. the "short-term" loss is roughly 0.094 to 0.18 of A_loss, depending on Fst)
  ## And then add the slow drift transient on top.
  c_short      <- 0.094 + 0.094 * (Fst / 0.9)   # linear interp
  short_loss   <- A_loss * c_short
  drift_extra  <- (1 - short_loss) * (1 - (1 - 1/(2*Ne_new))^t) -
                  (1 - 1/(2*Ne))^t * 0   # drift in NEW Ne, not old
  drift_extra  <- (1 - short_loss) * (1 - (1 - 1/(2*Ne_new))^t)
  total_loss   <- 1 - (1 - short_loss) * (1 - drift_extra/(1 - short_loss + 1e-12))
  ## simpler: total = short + (1-short)*drift_in_new
  total_loss   <- short_loss + (1 - short_loss) *
                  (1 - (1 - 1/(2*Ne_new))^t)
  pmin(total_loss, 0.99)
}

## Allelic richness short-term loss (GDAR)
expected_AR_decline <- function(A_loss, z_gdar = ZGDAR_MEAN) {
  1 - (1 - A_loss)^z_gdar
}

## ---- Apply per row ----
n <- nrow(d)
Fst_per_row     <- pmin(pmax(rnorm(n, FST_MEAN, FST_SD), 0), 0.95)
A_loss_per_row  <- pmin(pmax(rnorm(n, AREA_LOSS_MEAN, 0.20), 0), 0.95)

d$expected_pi_loss_S1_drift <- expected_pi_drift(d$Ne_used, d$t_gen)
d$expected_pi_loss_S2_decline_mean <-
  expected_pi_decline(d$Ne_used, d$t_gen,
                      A_loss = AREA_LOSS_MEAN, Fst = FST_MEAN)
d$expected_pi_loss_S3_decline_het <-
  expected_pi_decline(d$Ne_used, d$t_gen,
                      A_loss = A_loss_per_row, Fst = Fst_per_row)
d$expected_AR_loss_S2_decline_mean <-
  expected_AR_decline(AREA_LOSS_MEAN, ZGDAR_MEAN)
d$expected_AR_loss_S3_decline_het <-
  expected_AR_decline(A_loss_per_row,
                      runif(n, ZGDAR_RANGE[1], ZGDAR_RANGE[2]))

## Convert proportional loss to "% change" (negative if loss)
d$expected_pct_S1 <- -100 * d$expected_pi_loss_S1_drift
d$expected_pct_S2 <- -100 * d$expected_pi_loss_S2_decline_mean
d$expected_pct_S3 <- -100 * d$expected_pi_loss_S3_decline_het
d$expected_pct_AR_S2 <- -100 * d$expected_AR_loss_S2_decline_mean
d$expected_pct_AR_S3 <- -100 * d$expected_AR_loss_S3_decline_het

## ---- Aggregate expected meta-analytic effect sizes ----
agg <- data.frame(
  scenario = c("S1_drift_only", "S2_decline_mean", "S3_decline_het",
               "S2_AR", "S3_AR_het"),
  mean_expected_pct = c(
    mean(d$expected_pct_S1, na.rm = TRUE),
    mean(d$expected_pct_S2, na.rm = TRUE),
    mean(d$expected_pct_S3, na.rm = TRUE),
    mean(d$expected_pct_AR_S2, na.rm = TRUE),
    mean(d$expected_pct_AR_S3, na.rm = TRUE)
  ),
  median_expected_pct = c(
    median(d$expected_pct_S1, na.rm = TRUE),
    median(d$expected_pct_S2, na.rm = TRUE),
    median(d$expected_pct_S3, na.rm = TRUE),
    median(d$expected_pct_AR_S2, na.rm = TRUE),
    median(d$expected_pct_AR_S3, na.rm = TRUE)
  )
)
cat("\n--- Expected meta-analytic mean % change under each scenario ---\n")
print(agg)

## Stratify by generation interval
gen_strat <- d %>%
  mutate(gen_bin = cut(t_gen,
                       breaks = c(-Inf, 1, 2, 5, 10, 50, Inf),
                       labels = c("<=1", "1-2", "2-5", "5-10", "10-50", ">50"))) %>%
  group_by(gen_bin) %>%
  summarise(N = n(),
            S1 = mean(expected_pct_S1, na.rm = TRUE),
            S2 = mean(expected_pct_S2, na.rm = TRUE),
            S3 = mean(expected_pct_S3, na.rm = TRUE),
            AR_S2 = mean(expected_pct_AR_S2, na.rm = TRUE),
            .groups = "drop")
cat("\n--- Expected mean % change by gen interval bin ---\n")
print(gen_strat)

## Stratify by metric group (only π/He are relevant for π predictions)
metric_strat <- d %>%
  group_by(Diversity.Type.Group) %>%
  summarise(N = n(),
            S1 = mean(expected_pct_S1, na.rm = TRUE),
            S2 = mean(expected_pct_S2, na.rm = TRUE),
            S3 = mean(expected_pct_S3, na.rm = TRUE),
            .groups = "drop")
cat("\n--- Expected mean % change by metric group ---\n")
print(metric_strat)

## ---- Compare to Shaw observed % change (key columns) ----
## We have Early.Diversity and Recent.Diversity (numeric).
d$obs_pct <- with(d,
  ifelse(!is.na(Early.Diversity) & !is.na(Recent.Diversity) & Early.Diversity > 0,
         100 * (Recent.Diversity - Early.Diversity) / Early.Diversity, NA))

cat("\n--- Observed % change in Shaw data (where computable) ---\n")
cat(sprintf("N with computable %% change: %d\n", sum(!is.na(d$obs_pct))))
cat(sprintf("Mean %%: %.2f, Median %%: %.2f\n",
            mean(d$obs_pct, na.rm = TRUE),
            median(d$obs_pct, na.rm = TRUE)))
## Strip extreme outliers for robust mean
trimmed <- d$obs_pct[!is.na(d$obs_pct) & abs(d$obs_pct) < 200]
cat(sprintf("Trimmed (|pct|<200) N=%d, Mean %%: %.2f\n",
            length(trimmed), mean(trimmed)))

## ---- Save ----
write.csv(d[, c("PaperID", "RowID", "Binomen.rotl", "Diversity.Type",
                "Diversity.Type.Group", "t_gen", "Ne_used",
                "expected_pct_S1", "expected_pct_S2", "expected_pct_S3",
                "expected_pct_AR_S2", "expected_pct_AR_S3",
                "obs_pct")],
          file.path(NGL, "tmp/expected_per_row.csv"), row.names = FALSE)
write.csv(agg, file.path(NGL, "tmp/expected_aggregate.csv"), row.names = FALSE)
write.csv(gen_strat, file.path(NGL, "tmp/expected_by_gen.csv"), row.names = FALSE)
write.csv(metric_strat, file.path(NGL, "tmp/expected_by_metric.csv"), row.names = FALSE)

## ---- Quick figure: expected vs observed by gen bin ----
plt <- d %>%
  filter(Diversity.Type.Group %in% c("Group1", "Group2"),  # AR/A and pi/He
         !is.na(t_gen), t_gen > 0, t_gen < 100) %>%
  mutate(gen_bin = cut(t_gen,
                       breaks = c(0, 1, 2, 5, 10, 100),
                       labels = c("≤1", "1-2", "2-5", "5-10", "10-100"))) %>%
  group_by(gen_bin) %>%
  summarise(
    N             = n(),
    obs_mean      = mean(obs_pct[abs(obs_pct) < 200], na.rm = TRUE),
    expected_drift = mean(expected_pct_S1, na.rm = TRUE),
    expected_decline = mean(expected_pct_S2, na.rm = TRUE),
    expected_decline_het = mean(expected_pct_S3, na.rm = TRUE),
    .groups = "drop")
cat("\n--- Final comparison table (π/He + AR/A combined) ---\n")
print(plt)

write.csv(plt, file.path(NGL, "tmp/expected_vs_observed_by_gen.csv"),
          row.names = FALSE)

cat("\nDone. See tmp/expected_*.csv\n")
