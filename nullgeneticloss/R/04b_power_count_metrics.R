## 04b_power_count_metrics.R
## Per-row detection floor, version 2: a sampling-variance model that is
## appropriate for COUNT metrics (allelic richness AR, number of alleles A).
##
## Why: 04_power_analysis.R applies SE = sqrt(D(1-D)/(N sqrt(L))) to every
## metric. That bounded-fraction variance is defensible for He/Ho (a fraction
## in [0,1]) but meaningless for allele counts (D ~ 5 gives D(1-D) < 0) and for
## Ne. The resulting AR/A and Ne rows of tmp/power_by_metric.csv are wrong
## (audit C1; CHECKPOINT Phase 8). This script does NOT modify 04; it writes
## new files (suffix _v2).
##
## Model for AR / A (per-locus mean number of distinct alleles):
##   Ewens sampling formula, infinite-alleles model, n gene copies:
##     E[K_n]   = sum_{i=1}^{n} theta / (theta + i - 1)
##     Var[K_n] = sum_{i=1}^{n} theta (i - 1) / (theta + i - 1)^2
##   theta is calibrated per row so that E[K_n] = observed Early.Diversity.
##   Averaging over L = N.Loci loci: SE(AR) = sqrt(Var[K_n] / L).
##   n = 2 * AR.N for rarefied AR (rarefaction sample size, when reported;
##   otherwise 2 * min(N1, N2)); n = 2 * N1, 2 * N2 for raw A.
##   SE_diff = sqrt(SE_early^2 + SE_recent^2);
##   minimum detectable % change at 80% power, alpha = 0.05 (two-sided):
##     floor = 2.8 * SE_diff / D0 * 100          (same convention as 04)
##   Var[K_n] under Ewens is the full (genealogy + multinomial) variance of an
##   independent sample. Two sensitivity variants are also written:
##     floor_cond: only the multinomial (conditional-on-population) part of the
##                 variance, obtained by subtracting Var_p[E[K_n|p]] over
##                 Poisson-Dirichlet(theta) population frequencies (stick-
##                 breaking simulation). Lower bound on SE for paired loci
##                 sampled a few generations apart.
##     floor_smm:  Ewens variance inflated by the SMM/IAM variance ratio at the
##                 same E[K_n] (from scripts/sim_smm_allele_count_variance.py,
##                 tmp/smm_allele_count_variance.csv), if that file exists.
## He / pi (Group2) and Ho (Group3): unchanged from 04 (same formula, same
##   numbers), so the He/pi line of the table is identical to the v1 table.
## Ne / Nb (Group4): no floor. The sampling variance of Ne depends on the
##   estimator (LD-Ne, temporal, sibship) and on the unknown true Ne; no
##   closed-form sampling model applies across rows. Where a CI/SE is reported
##   the implied CV is summarised instead.
## Empirical check: rows that report an error for AR/A (Error.Type SD or SE;
##   Did.You.Calculate.Mean.and.or.SD. tells whether Shaw computed the SD
##   across loci themselves) are compared with the model's per-locus SD and SE.
##
## Run from nullgeneticloss/:  /usr/local/bin/Rscript R/04b_power_count_metrics.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(tidyr)
})

## ---- paths (relative; no absolute /Users paths) ----
NGL <- if (file.exists("R/04b_power_count_metrics.R")) getwd() else
  file.path(here::here(), "nullgeneticloss")
PROJ <- dirname(NGL)
DATA <- file.path(PROJ, "Supporting Data 3 (systematic review dataset)- Final Dataset.csv")
stopifnot(file.exists(DATA))
dir.create(file.path(NGL, "tmp"), showWarnings = FALSE)
dir.create(file.path(NGL, "figs"), showWarnings = FALSE)

Z80 <- 2.8   # z_{0.975} + z_{0.80} = 1.96 + 0.84, as in 04

d <- read.csv(DATA, check.names = TRUE, stringsAsFactors = FALSE)
num_cols <- c("Early.Sample.N", "Recent.Sample.N", "N.Loci", "N.bp", "AR.N",
              "Early.Diversity", "Recent.Diversity",
              "Number.of.Datapoints.in.Calculation.Early",
              "Number.of.Datapoints.in.Calculation.Recent")
for (col in num_cols) d[[col]] <- suppressWarnings(as.numeric(d[[col]]))
d$Early.Error.num  <- suppressWarnings(as.numeric(d$Early.Error))
d$Recent.Error.num <- suppressWarnings(as.numeric(d$Recent.Error))

d$D0 <- d$Early.Diversity
d$D0[is.na(d$D0) | d$D0 <= 0] <- NA
d$N1 <- pmax(d$Early.Sample.N, 1)
d$N2 <- pmax(d$Recent.Sample.N, 1)
d$N_h <- 2 / (1 / d$N1 + 1 / d$N2)
d$L <- d$N.Loci
d$L_missing <- is.na(d$L) | d$L <= 0
d$L[d$L_missing] <- 1

## =====================================================================
## 1. He / pi and Ho: identical to 04 (kept for the comparison table)
## =====================================================================
se_div <- function(D0, N, L) {
  Dc <- pmin(pmax(D0, 1e-3), 0.999)
  sqrt(Dc * (1 - Dc) / (N * sqrt(pmax(L, 1))))
}
d$SE0_v1 <- se_div(d$D0, d$N_h, d$L)
d$floor_v1 <- Z80 * 100 * sqrt(2) * d$SE0_v1 / d$D0
d$floor_v1[!is.finite(d$floor_v1)] <- NA

## =====================================================================
## 2. Ewens sampling formula for allele counts
## =====================================================================
ewens_EK <- function(theta, n) {
  i <- seq_len(n); sum(theta / (theta + i - 1))
}
ewens_VarK <- function(theta, n) {
  i <- seq_len(n); sum(theta * (i - 1) / (theta + i - 1)^2)
}
## Solve E[K_n](theta) = K for theta (E[K_n] rises monotonically from 1 to n)
solve_theta <- function(K, n) {
  if (is.na(K) || is.na(n) || n < 2 || K <= 1 || K >= n) return(NA_real_)
  exp(uniroot(function(lt) ewens_EK(exp(lt), n) - K,
              lower = log(1e-8), upper = log(1e8), tol = 1e-10)$root)
}
## Conditional (multinomial-only) variance: Var[K_n] - Var_p[E[K_n | p]]
## with p ~ Poisson-Dirichlet(theta) via stick-breaking (GEM).
cond_var_K <- function(theta, n, ndraw = 400, seed = 1) {
  set.seed(seed)
  M <- min(4000L, max(100L, ceiling(40 * (1 + theta))))  # residual mass (theta/(1+theta))^M ~ e^-40
  V <- matrix(rbeta(ndraw * M, 1, theta), nrow = ndraw)
  logq <- t(apply(log1p(-V), 1, cumsum))               # log prod (1-V_j)
  P <- V * cbind(1, exp(logq[, -M, drop = FALSE]))     # stick lengths
  EKp <- rowSums(1 - (1 - P)^n)                        # E[K_n | p]
  max(ewens_VarK(theta, n) - var(EKp), 0)
}

## ---- which Group1 rows the model applies to ----
g1_count_types <- c("A", "AR")
K_MAX <- 50   # alleles per locus; above this the value is almost surely a total over loci
d$count_reason <- NA_character_
is_g1 <- d$Diversity.Type.Group == "Group1"
d$count_reason[is_g1 & !(d$Diversity.Type %in% g1_count_types)] <-
  "metric is not a per-locus allele count (NPL, pA, TA, Other1)"
d$count_reason[is_g1 & d$Diversity.Type %in% g1_count_types & is.na(d$D0)] <-
  "Early.Diversity missing"
d$count_reason[is_g1 & d$Diversity.Type %in% g1_count_types & !is.na(d$D0) & d$D0 <= 1] <-
  "allele count <= 1 per locus (not interpretable as K_n)"
d$count_reason[is_g1 & d$Diversity.Type %in% g1_count_types & !is.na(d$D0) & d$D0 > K_MAX] <-
  sprintf("allele count > %d per locus (likely a total over loci)", K_MAX)

## sample size in gene copies
d$n_early <- NA_real_; d$n_recent <- NA_real_; d$n_basis <- NA_character_
ar <- is_g1 & d$Diversity.Type == "AR"
a  <- is_g1 & d$Diversity.Type == "A"
## AR: rarefied to AR.N individuals when given (if AR.N exceeds both samples it
## is read as gene copies); otherwise to the smaller sample.
arN <- ifelse(!is.na(d$AR.N) & d$AR.N > pmax(d$N1, d$N2), d$AR.N / 2, d$AR.N)
arN[is.na(arN)] <- pmin(d$N1, d$N2)[is.na(arN)]
d$n_early[ar]  <- 2 * arN[ar];  d$n_recent[ar] <- 2 * arN[ar]
d$n_basis[ar]  <- ifelse(!is.na(d$AR.N[ar]), "2*AR.N (rarefaction size)", "2*min(N1,N2)")
d$n_early[a]   <- 2 * d$N1[a];  d$n_recent[a] <- 2 * d$N2[a]
d$n_basis[a]   <- "2*N1, 2*N2"
bad_n <- is_g1 & d$Diversity.Type %in% g1_count_types & is.na(d$count_reason) &
  (is.na(d$n_early) | is.na(d$n_recent) | d$D0 >= pmin(d$n_early, d$n_recent))
d$count_reason[bad_n] <- "sample size missing or fewer gene copies than alleles"

ok <- is_g1 & d$Diversity.Type %in% g1_count_types & is.na(d$count_reason)
cat(sprintf("Group1 rows: %d; A/AR rows: %d; modelled: %d\n",
            sum(is_g1), sum(is_g1 & d$Diversity.Type %in% g1_count_types), sum(ok)))
print(table(d$count_reason[is_g1], useNA = "ifany"))

d$theta <- NA_real_; d$VarK_early <- NA_real_; d$VarK_recent <- NA_real_
d$VarK_early_cond <- NA_real_; d$VarK_recent_cond <- NA_real_
idx <- which(ok)
for (j in idx) {
  th <- solve_theta(d$D0[j], d$n_early[j])
  if (is.na(th)) { d$count_reason[j] <- "theta not solvable"; next }
  d$theta[j]       <- th
  d$VarK_early[j]  <- ewens_VarK(th, d$n_early[j])
  d$VarK_recent[j] <- ewens_VarK(th, d$n_recent[j])
  d$VarK_early_cond[j]  <- cond_var_K(th, d$n_early[j],  seed = j)
  d$VarK_recent_cond[j] <- if (d$n_recent[j] == d$n_early[j]) d$VarK_early_cond[j] else
    cond_var_K(th, d$n_recent[j], seed = j + 1e6)
}
ok <- is_g1 & !is.na(d$theta)

d$SE_early_ewens  <- sqrt(d$VarK_early / d$L)
d$SE_recent_ewens <- sqrt(d$VarK_recent / d$L)
d$SE_diff_ewens   <- sqrt(d$SE_early_ewens^2 + d$SE_recent_ewens^2)
d$floor_ewens     <- Z80 * d$SE_diff_ewens / d$D0 * 100
d$floor_cond      <- Z80 * sqrt((d$VarK_early_cond + d$VarK_recent_cond) / d$L) / d$D0 * 100

## ---- SMM inflation factor (optional, from msprime grid) ----
smm_file <- file.path(NGL, "tmp", "smm_allele_count_variance.csv")
d$smm_var_ratio <- NA_real_
if (file.exists(smm_file)) {
  sm <- read.csv(smm_file)
  ## for each n_dip, variance ratio SMM/IAM at matched mean K, as a function of
  ## mean K (interpolate on the IAM mean-K axis)
  ratio_at <- function(n_genes, K) {
    nd <- sort(unique(sm$n_genes))
    nn <- nd[which.min(abs(log(nd) - log(n_genes)))]
    si <- sm[sm$model == "IAM" & sm$n_genes == nn, ]; si <- si[order(si$mean_K), ]
    ss <- sm[sm$model == "SMM" & sm$n_genes == nn, ]; ss <- ss[order(ss$mean_K), ]
    Kc <- min(max(K, max(si$mean_K[1], ss$mean_K[1])), min(max(si$mean_K), max(ss$mean_K)))
    vi <- approx(si$mean_K, si$var_K, xout = Kc, rule = 2)$y
    vs <- approx(ss$mean_K, ss$var_K, xout = Kc, rule = 2)$y
    vs / vi
  }
  d$smm_var_ratio[ok] <- mapply(ratio_at, d$n_early[ok], d$D0[ok])
  d$floor_smm <- d$floor_ewens * sqrt(d$smm_var_ratio)
  cat(sprintf("\nSMM/IAM variance ratio at matched E[K]: median %.2f (IQR %.2f-%.2f)\n",
              median(d$smm_var_ratio, na.rm = TRUE),
              quantile(d$smm_var_ratio, .25, na.rm = TRUE),
              quantile(d$smm_var_ratio, .75, na.rm = TRUE)))
  ## Ewens-formula check against the IAM simulation
  si <- sm[sm$model == "IAM", ]
  si$EK_formula  <- mapply(ewens_EK,   si$theta, si$n_genes)
  si$VarK_formula <- mapply(ewens_VarK, si$theta, si$n_genes)
  cat(sprintf("Ewens formula vs IAM simulation: E[K] rel. error median %.3f, Var[K] rel. error median %.3f\n",
              median(abs(si$mean_K / si$EK_formula - 1)),
              median(abs(si$var_K / si$VarK_formula - 1))))
  write.csv(si, file.path(NGL, "tmp", "ewens_formula_check_v2.csv"), row.names = FALSE)
} else {
  d$floor_smm <- NA_real_
  cat("\n(no SMM grid found; floor_smm left NA)\n")
}

## =====================================================================
## 3. Empirical check against reported errors (Group1 A/AR rows)
## =====================================================================
## Reported errors: Error.Type in {SD, SE}; "Did.You.Calculate" = Yes means Shaw
## et al. computed the SD across the study's per-locus values, with
## Number.of.Datapoints.in.Calculation.Early loci.
val <- d[ok & d$Error.Type %in% c("SD", "SE") & !is.na(d$Early.Error.num), ]
val$model_sd_locus <- sqrt(val$VarK_early)            # per-locus SD of K_n
val$model_se_mean  <- val$SE_early_ewens              # SE of the L-locus mean
val$L_calc <- ifelse(!is.na(val$Number.of.Datapoints.in.Calculation.Early),
                     val$Number.of.Datapoints.in.Calculation.Early, val$L)
val$emp_type <- with(val, ifelse(Error.Type == "SE", "reported SE",
                   ifelse(Did.You.Calculate.Mean.and.or.SD. == "Yes",
                          "SD across loci (computed by Shaw et al.)", "reported SD")))
## put the empirical error on the same footing as the model quantity
val$emp_sd_locus <- with(val, ifelse(Error.Type == "SD", Early.Error.num, Early.Error.num * sqrt(L_calc)))
val$emp_se_mean  <- with(val, ifelse(Error.Type == "SE", Early.Error.num, Early.Error.num / sqrt(L_calc)))
val$ratio_emp_over_model <- val$emp_se_mean / val$model_se_mean
## detection floor implied by the reported errors themselves (early error used
## for both time points when the recent error is missing)
val$Recent.Error.num[is.na(val$Recent.Error.num)] <- val$Early.Error.num[is.na(val$Recent.Error.num)]
val$emp_se_recent <- with(val, ifelse(Error.Type == "SE", Recent.Error.num, Recent.Error.num / sqrt(L_calc)))
val$floor_empirical <- Z80 * sqrt(val$emp_se_mean^2 + val$emp_se_recent^2) / val$D0 * 100

val_sum <- val %>%
  group_by(emp_type) %>%
  summarise(N = n(),
            median_ratio_emp_over_model = median(ratio_emp_over_model, na.rm = TRUE),
            p25_ratio = quantile(ratio_emp_over_model, .25, na.rm = TRUE),
            p75_ratio = quantile(ratio_emp_over_model, .75, na.rm = TRUE),
            spearman_rho = suppressWarnings(cor(emp_se_mean, model_se_mean, method = "spearman", use = "complete.obs")),
            median_floor_model = median(floor_ewens, na.rm = TRUE),
            median_floor_empirical = median(floor_empirical, na.rm = TRUE),
            pct_detect_6_model = 100 * mean(floor_ewens < 6, na.rm = TRUE),
            pct_detect_6_empirical = 100 * mean(floor_empirical < 6, na.rm = TRUE),
            .groups = "drop")
cat("\n--- Empirical check: reported errors vs Ewens model (Group1 A/AR) ---\n")
print(as.data.frame(val_sum), digits = 3)
write.csv(val_sum, file.path(NGL, "tmp", "power_count_validation_v2.csv"), row.names = FALSE)
write.csv(val %>% select(PaperID, RowID, Diversity.Type, Marker.Type.Grouped, N1, N2, AR.N,
                         L, L_calc, D0, Error.Type, Did.You.Calculate.Mean.and.or.SD., emp_type,
                         Early.Error.num, emp_sd_locus, emp_se_mean, model_sd_locus, model_se_mean,
                         ratio_emp_over_model, floor_ewens, floor_empirical),
          file.path(NGL, "tmp", "power_count_validation_rows_v2.csv"), row.names = FALSE)

## ---- same empirical floor for ALL groups (model-free, like-for-like) ----
## Rows with a reported SD (across loci; Did.You.Calculate = Yes means Shaw et
## al. computed it from the study's per-locus values) or a reported SE.
emp <- d %>% filter(Error.Type %in% c("SD", "SE"), !is.na(Early.Error.num), !is.na(D0),
                    Diversity.Type.Group %in% c("Group1", "Group2", "Group3"),
                    !(Diversity.Type.Group == "Group1" & !is.na(count_reason)))
emp$L_calc <- ifelse(!is.na(emp$Number.of.Datapoints.in.Calculation.Early),
                     emp$Number.of.Datapoints.in.Calculation.Early, emp$L)
emp$Recent.Error.num[is.na(emp$Recent.Error.num)] <- emp$Early.Error.num[is.na(emp$Recent.Error.num)]
emp$se_e <- with(emp, ifelse(Error.Type == "SE", Early.Error.num,  Early.Error.num  / sqrt(L_calc)))
emp$se_r <- with(emp, ifelse(Error.Type == "SE", Recent.Error.num, Recent.Error.num / sqrt(L_calc)))
emp$floor_empirical <- Z80 * sqrt(emp$se_e^2 + emp$se_r^2) / emp$D0 * 100
emp$floor_model <- ifelse(emp$Diversity.Type.Group == "Group1", emp$floor_ewens, emp$floor_v1)
emp_sum <- emp %>% group_by(Diversity.Type.Group) %>%
  summarise(N = n(), N_SD_calc = sum(Error.Type == "SD" & Did.You.Calculate.Mean.and.or.SD. == "Yes"),
            N_SD_reported = sum(Error.Type == "SD" & Did.You.Calculate.Mean.and.or.SD. != "Yes"),
            N_SE_reported = sum(Error.Type == "SE"),
            median_floor_empirical = median(floor_empirical, na.rm = TRUE),
            p25_floor_empirical = quantile(floor_empirical, .25, na.rm = TRUE),
            p75_floor_empirical = quantile(floor_empirical, .75, na.rm = TRUE),
            pct_detect_6_empirical = 100 * mean(floor_empirical < 6, na.rm = TRUE),
            median_floor_model = median(floor_model, na.rm = TRUE),
            pct_detect_6_model = 100 * mean(floor_model < 6, na.rm = TRUE),
            median_ratio_model_over_empirical = median(floor_model / floor_empirical, na.rm = TRUE),
            spearman_rho = suppressWarnings(cor(floor_model, floor_empirical, method = "spearman", use = "complete.obs")),
            .groups = "drop")
cat("\n--- Model-free floor from the studies' own reported errors, all groups ---\n")
print(as.data.frame(emp_sum), digits = 3)
write.csv(emp_sum, file.path(NGL, "tmp", "power_empirical_by_metric_v2.csv"), row.names = FALSE)

## =====================================================================
## 4. Ne / Nb: no floor; CV implied by reported errors where available
## =====================================================================
g4 <- d[d$Diversity.Type.Group == "Group4", ]
zfac <- c("95CL" = 1.96, "95HPD" = 1.96, "90CL" = 1.645, "90HPD" = 1.645, "80HPD" = 1.2816)
ci <- strsplit(g4$Early.Error, ";")
lo <- suppressWarnings(as.numeric(sapply(ci, function(x) if (length(x) == 2) x[1] else NA)))
hi <- suppressWarnings(as.numeric(sapply(ci, function(x) if (length(x) == 2) x[2] else NA)))
g4$se_implied <- NA_real_
isci <- g4$Error.Type %in% names(zfac) & !is.na(lo) & !is.na(hi) & is.finite(hi)
g4$se_implied[isci] <- (hi[isci] - lo[isci]) / (2 * zfac[g4$Error.Type[isci]])
isse <- g4$Error.Type %in% c("SE", "SD") & !is.na(g4$Early.Error.num)
g4$se_implied[isse] <- g4$Early.Error.num[isse]
g4$cv_reported <- g4$se_implied / g4$D0
g4$floor_from_reported_cv <- Z80 * sqrt(2) * g4$cv_reported * 100   # if both time points had this CV
ne_sum <- g4 %>% filter(!is.na(cv_reported)) %>%
  summarise(N_with_error = n(), N_total = nrow(g4),
            median_cv = median(cv_reported), p25_cv = quantile(cv_reported, .25),
            p75_cv = quantile(cv_reported, .75),
            median_floor_from_reported_cv = median(floor_from_reported_cv),
            pct_detect_6_from_reported_cv = 100 * mean(floor_from_reported_cv < 6))
cat("\n--- Ne/Nb: CV implied by reported CI/SE (no model floor computed) ---\n")
print(as.data.frame(ne_sum), digits = 3)
write.csv(ne_sum, file.path(NGL, "tmp", "power_ne_reported_cv_v2.csv"), row.names = FALSE)

## =====================================================================
## 5. Combined per-row table and summary by metric group
## =====================================================================
d$floor_v2 <- NA_real_
d$method_v2 <- NA_character_
g23 <- d$Diversity.Type.Group %in% c("Group2", "Group3")
d$floor_v2[g23] <- d$floor_v1[g23]
d$method_v2[g23] <- "bounded-fraction SE (as 04_power_analysis.R)"
d$floor_v2[ok] <- d$floor_ewens[ok]
d$method_v2[ok] <- "Ewens sampling variance of allele counts"
d$method_v2[is_g1 & !ok] <- paste("excluded:", d$count_reason[is_g1 & !ok])
d$method_v2[d$Diversity.Type.Group == "Group4"] <- "excluded: Ne sampling variance is estimator-dependent"

old <- read.csv(file.path(NGL, "tmp", "power_by_metric.csv"))
lab <- c(Group1 = "AR / A (allelic)", Group2 = "He / pi", Group3 = "Ho", Group4 = "Ne / Nb")
summ <- function(x) c(N = sum(!is.na(x)), median_floor = median(x, na.rm = TRUE),
                      p25_floor = unname(quantile(x, .25, na.rm = TRUE)),
                      p75_floor = unname(quantile(x, .75, na.rm = TRUE)),
                      pct_detect_6 = 100 * mean(x < 6, na.rm = TRUE),
                      pct_detect_1 = 100 * mean(x < 1, na.rm = TRUE))
by_metric <- lapply(names(lab), function(g) {
  x <- d$floor_v2[d$Diversity.Type.Group == g]
  s <- summ(x)
  data.frame(Diversity.Type.Group = g, Metric = lab[[g]],
             N_rows = sum(d$Diversity.Type.Group == g),
             N = unname(s["N"]), median_floor = unname(s["median_floor"]),
             p25_floor = unname(s["p25_floor"]), p75_floor = unname(s["p75_floor"]),
             pct_detect_6 = unname(s["pct_detect_6"]), pct_detect_1 = unname(s["pct_detect_1"]),
             method = if (g == "Group1") "Ewens (IAM) sampling variance; A and AR rows only"
                      else if (g == "Group4") "excluded (estimator-dependent variance)"
                      else "bounded-fraction SE, unchanged from 04",
             old_N = old$N[old$Diversity.Type.Group == g],
             old_median_floor = old$median_floor[old$Diversity.Type.Group == g],
             old_pct_detect_6 = old$pct_detect_6[old$Diversity.Type.Group == g])
}) %>% bind_rows()
by_metric[by_metric$Diversity.Type.Group == "Group4", c("N", "median_floor", "p25_floor", "p75_floor",
                                                      "pct_detect_6", "pct_detect_1")] <- NA
## sensitivity rows for AR/A
sens <- data.frame(
  variant = c("Ewens (primary)", "conditional multinomial only (lower bound SE)",
              "Ewens x SMM/IAM ratio", "reported errors (rows with SD/SE)"),
  N = c(sum(!is.na(d$floor_ewens)), sum(!is.na(d$floor_cond)), sum(!is.na(d$floor_smm)), nrow(val)),
  median_floor = c(median(d$floor_ewens, na.rm = TRUE), median(d$floor_cond, na.rm = TRUE),
                   median(d$floor_smm, na.rm = TRUE), median(val$floor_empirical, na.rm = TRUE)),
  p25_floor = c(quantile(d$floor_ewens, .25, na.rm = TRUE), quantile(d$floor_cond, .25, na.rm = TRUE),
                quantile(d$floor_smm, .25, na.rm = TRUE), quantile(val$floor_empirical, .25, na.rm = TRUE)),
  p75_floor = c(quantile(d$floor_ewens, .75, na.rm = TRUE), quantile(d$floor_cond, .75, na.rm = TRUE),
                quantile(d$floor_smm, .75, na.rm = TRUE), quantile(val$floor_empirical, .75, na.rm = TRUE)),
  pct_detect_6 = c(100 * mean(d$floor_ewens < 6, na.rm = TRUE), 100 * mean(d$floor_cond < 6, na.rm = TRUE),
                   100 * mean(d$floor_smm < 6, na.rm = TRUE), 100 * mean(val$floor_empirical < 6, na.rm = TRUE)))

cat("\n--- Detection floor by metric group, v2 (old values from 04 alongside) ---\n")
print(as.data.frame(by_metric %>% select(-method)), digits = 3)
cat("\n--- AR/A sensitivity variants ---\n")
print(sens, digits = 3)

## AR/A vs He/pi for the SAME marker (microsatellites) and matched study design
cat("\n--- Microsatellite rows only: AR/A (Ewens) vs He (04 formula) ---\n")
ms <- d %>% filter(Marker.Type.Grouped == "Microsatellite", !is.na(floor_v2),
                   Diversity.Type.Group %in% c("Group1", "Group2"))
print(ms %>% group_by(Diversity.Type.Group) %>%
        summarise(N = n(), median_floor = median(floor_v2), pct_detect_6 = 100 * mean(floor_v2 < 6),
                  median_N1 = median(N1), median_L = median(L), .groups = "drop"), digits = 3)
## Paired: studies reporting both AR/A and He on the same marker, same N and L
pair <- d %>% filter(!is.na(floor_v2), Diversity.Type.Group %in% c("Group1", "Group2")) %>%
  group_by(PaperID, Binomen.rotl, Marker.Type.Grouped, N1, N2, L) %>%
  summarise(fl_AR = median(floor_v2[Diversity.Type.Group == "Group1"]),
            fl_He = median(floor_v2[Diversity.Type.Group == "Group2"]), .groups = "drop") %>%
  filter(!is.na(fl_AR), !is.na(fl_He))
cat(sprintf("\nPaired study x species x marker x N x L cells with both AR/A and He/pi: %d; median floor AR/A %.1f%%, He/pi %.1f%%; AR/A floor lower in %.0f%% of cells\n",
            nrow(pair), median(pair$fl_AR), median(pair$fl_He), 100 * mean(pair$fl_AR < pair$fl_He)))
write.csv(pair, file.path(NGL, "tmp", "power_paired_AR_vs_He_v2.csv"), row.names = FALSE)

## Typical-study CV comparison (for the Text S4 '~20x' sentence)
th_typ <- solve_theta(5.4, 80)
cat(sprintf("\nTypical microsatellite study (n=40 ind, L=10, K=5.4 alleles/locus, He=0.5):\n  theta=%.2f; per-locus SD(K)=%.2f; CV(AR mean over L)=%.3f; CV(He, 04 formula)=%.3f; CV(He, binomial 2/(nL))=%.3f\n",
            th_typ, sqrt(ewens_VarK(th_typ, 80)), sqrt(ewens_VarK(th_typ, 80) / 10) / 5.4,
            se_div(0.5, 40, 10) / 0.5, sqrt(2 * 0.5 * 0.5 / (40 * 10)) / 0.5))

write.csv(by_metric, file.path(NGL, "tmp", "power_by_metric_v2.csv"), row.names = FALSE)
write.csv(sens, file.path(NGL, "tmp", "power_count_sensitivity_v2.csv"), row.names = FALSE)
write.csv(d %>% select(PaperID, RowID, Binomen.rotl, Diversity.Type, Diversity.Type.Group,
                       Marker.Type.Grouped, N1, N2, AR.N, n_early, n_recent, n_basis, L, L_missing, D0,
                       theta, VarK_early, VarK_recent, SE_early_ewens, SE_recent_ewens,
                       floor_v1, floor_ewens, floor_cond, smm_var_ratio, floor_smm,
                       floor_v2, method_v2),
          file.path(NGL, "tmp", "per_row_power_v2.csv"), row.names = FALSE)

## =====================================================================
## 6. Figure: same style as figs/detection_floor.pdf, faceted by metric group
## =====================================================================
theme_paper <- function() {
  theme_minimal(base_family = "serif") +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.ticks = element_line(color = "grey"),
          legend.position = "bottom")
}
XMAX <- 100
dfig <- d %>%
  filter(!is.na(floor_v2), Diversity.Type.Group %in% c("Group1", "Group2", "Group3"),
         Marker.Type.Grouped %in% c("Microsatellite", "Allozyme", "SNPs", "Nucleotide", "Haplotype")) %>%
  mutate(Metric = factor(lab[Diversity.Type.Group], levels = lab[c("Group2", "Group1", "Group3")]),
         floor_plot = pmin(floor_v2, XMAX))
n_trunc <- sum(dfig$floor_v2 > XMAX)
p <- ggplot(dfig, aes(x = floor_plot, fill = Marker.Type.Grouped)) +
  geom_histogram(binwidth = 2, boundary = 0, alpha = 0.7, color = "white") +
  geom_vline(xintercept = 1, color = "navy", linetype = "dashed") +
  geom_vline(xintercept = 6, color = "red",  linetype = "dashed") +
  annotate("text", x = 1.5, y = Inf, vjust = 1.5, hjust = 0,
           label = "1% (cited Shaw signal)", color = "navy", size = 3) +
  annotate("text", x = 6.5, y = Inf, vjust = 3.0, hjust = 0,
           label = "6% (Mualim short-term)", color = "red", size = 3) +
  scale_x_continuous(limits = c(0, XMAX + 2), breaks = seq(0, XMAX, 20)) +
  facet_wrap(~Metric, ncol = 1, scales = "free_y") +
  labs(x = "Minimum detectable % change at 80% power (values > 100% shown at 100)",
       y = "Number of observations", fill = "Marker",
       title = "Detection floor across the Shaw dataset, by metric",
       subtitle = "He/pi, Ho: bounded-fraction sampling SE; AR/A: Ewens sampling variance of allele counts; Ne/Nb not computable") +
  theme_paper()
ggsave(file.path(NGL, "figs", "detection_floor_v2.pdf"), p, width = 8, height = 8)
ggsave(file.path(NGL, "figs", "detection_floor_v2.png"), p, width = 8, height = 8, dpi = 200)
cat(sprintf("\nFigure: %d rows plotted, %d with floor > %d%% shown at %d.\n", nrow(dfig), n_trunc, XMAX, XMAX))
cat("\nDone.\n")
