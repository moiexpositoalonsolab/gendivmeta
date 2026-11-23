## 20_b7_theory_checks.R — B7 premise audit (population-genetic theory & inverse models), 2026-10-25
## Numerical checks of every theoretical / inverse-model claim in the appendix, Text S4, Summary and main text.
## Run from gendivmeta/nullgeneticloss/:  Rscript R/20_b7_theory_checks.R
## Outputs: tmp/b7_*.csv (one per check block) and a printed log.
suppressPackageStartupMessages({library(data.table)})
set.seed(20261025)
dir.create("tmp", showWarnings = FALSE)
H <- function(n) sum(1/seq_len(n))                     # harmonic number H_n
Nfree <- function(X, t) 1/(2*(1 - (1 - X)^(1/t)))       # mutation-free inversion (X as a fraction)
Xmut  <- function(N1, N0, t) (1 - N1/N0)*(1 - (1 - 1/(2*N1))^t)
Nmut  <- function(X, t, N0) uniroot(function(N) Xmut(N, N0, t) - X, c(1.0001, N0 - 1e-6))$root
out <- list()

## ---- A. Inversions: "-10% needs ~24 for ~5 generations"; with-mutation; 1.4% in 10 vs 2 generations ----------
A <- rbind(
  data.frame(case = "10% in 5 gen, mutation-free", N0 = NA, N1 = Nfree(0.10, 5)),
  data.frame(case = "10% in 5 gen, with mutation", N0 = c(100, 1000, 10000), N1 = sapply(c(100, 1000, 10000), function(N0) Nmut(0.10, 5, N0))),
  data.frame(case = "1.4% in 10 gen, mutation-free", N0 = NA, N1 = Nfree(0.014, 10)),
  data.frame(case = "1.4% in 10 gen, with mutation", N0 = 10000, N1 = Nmut(0.014, 10, 10000)),
  data.frame(case = "1.4% in 2 gen (median interval), mutation-free", N0 = NA, N1 = Nfree(0.014, 2)),
  data.frame(case = "1.4% in 2 gen (median interval), with mutation", N0 = 10000, N1 = Nmut(0.014, 2, 10000)),
  data.frame(case = "50% Ne loss, 10 gen: % pi loss", N0 = c(100, 1000, 10000), N1 = 100*Xmut(c(50, 500, 5000), c(100, 1000, 10000), 10)))
A$N1 <- signif(A$N1, 4); out$A <- A; print(A)
fwrite(A, "tmp/b7_inversions.csv")

## ---- B. N1 inversion of Fig. 2a / Fig. S26 / Fig. S24: reproduce the code and the percent bug ------------------
## functions-gendivmeta.R::G_inv_drift_population_loss passes the FRACTION Mxzero to G_estim_drift, which computes
## retained <- 1 - X/100 (i.e. treats X as a percentage) -> N1 inflated ~100-fold.
d <- fread("../tmp/dfpici.csv")
s <- d[SE.Percent.Change < 5]                              # dfpicisubset as in the Rmd (BIG_SUBSET chunk)
sig <- s[pvalue_color == -1 & !is.na(Percent.Change)]
X <- pmin(pmax(-sig$Percent.Change/100, 0), 1)
t_code <- round(sig$Gen.interval + 1); t_raw <- pmax(sig$Gen.interval, 0.05)
B <- data.frame(species = sig$Binomen.rotl, pct_change = round(sig$Percent.Change, 2), upperCI = round(sig$Upper.CI, 2),
                gen_interval = round(sig$Gen.interval, 2), t_used_in_code = t_code,
                N1_code_bug = round(1/(2*(1 - (1 - X/100)^(1/t_code)))),        # what the knit reports
                N1_fixed_t_plus1 = round(Nfree(X, t_code), 1),
                N1_fixed_raw_t = round(Nfree(X, t_raw), 1),
                N1_fixed_raw_t_at_CI_bound = round(Nfree(pmax(-sig$Upper.CI/100, 1e-6), t_raw), 1),
                N1_1a_code_bug = round(1/(2*(1 - (1 - X/100)))), N1_1a_fixed = round(1/(2*X), 1),
                area_loss_GDAR_z05 = round(100*(1 - (1 - X)^(1/0.05)), 1), area_loss_GDAR_z03 = round(100*(1 - (1 - X)^(1/0.03)), 1))
print(B)
Bs <- data.frame(stat = c("n obs (SE%<5 subset, Bonferroni declines)", "n species", "median N1 as knit (bug)", "range as knit",
                          "median N1 fixed, t = interval+1", "range fixed t+1", "median N1 fixed, raw t", "range fixed raw t",
                          "median N1 at CI bound nearest zero, raw t", "median 1a N1 as knit", "median 1a N1 fixed",
                          "median area loss z=0.05", "IQR area loss z=0.05"),
                 value = c(nrow(sig), length(unique(sig$Binomen.rotl)), median(B$N1_code_bug), paste(range(B$N1_code_bug), collapse = "-"),
                           median(B$N1_fixed_t_plus1), paste(range(B$N1_fixed_t_plus1), collapse = "-"),
                           median(B$N1_fixed_raw_t), paste(range(B$N1_fixed_raw_t), collapse = "-"),
                           median(B$N1_fixed_raw_t_at_CI_bound), median(B$N1_1a_code_bug), median(B$N1_1a_fixed),
                           median(B$area_loss_GDAR_z05), paste(quantile(B$area_loss_GDAR_z05, c(.25, .75)), collapse = "-")))
print(Bs); fwrite(B, "tmp/b7_N1_inversion_significant.csv"); fwrite(Bs, "tmp/b7_N1_inversion_summary.csv")
## all-row version: how many of the 324 subset rows change N1 by the bug
Xall <- pmin(pmax(-s$Percent.Change/100, 0), 1); tall <- round(s$Gen.interval + 1)
ratio <- (1/(2*(1 - (1 - Xall/100)^(1/tall)))) / Nfree(Xall, tall)
cat("bug inflation factor over declining subset rows: median", median(ratio[Xall > 0], na.rm = TRUE), "range", range(ratio[Xall > 0], na.rm = TRUE), "\n")

## ---- C. Scenario 1a allele loss: harmonic vs hypergeometric; 29% example; two-step (survivors then reproduction) --
spec_loss_hyper <- function(N0, N1) { i <- 1:(2*N0 - 1); f <- 1/i
  pabs <- exp(lchoose(2*N0 - i, 2*N1) - lchoose(2*N0, 2*N1)); sum(f*pabs)/sum(f) }
spec_loss_binom <- function(N0, N1) { i <- 1:(2*N0 - 1); f <- 1/i; sum(f*(1 - i/(2*N0))^(2*N1))/sum(f) }
two_step <- function(N0, N1) {   # survivors (hypergeometric) then one WF generation at N1 (binomial from survivors' counts)
  i <- 1:(2*N0 - 1); f <- 1/i; j <- 0:(2*N1); tot <- 0
  for (k in seq_along(i)) { pj <- dhyper(j, i[k], 2*N0 - i[k], 2*N1); tot <- tot + f[k]*sum(pj*(1 - j/(2*N1))^(2*N1)) }
  tot/sum(f) }
three_bin <- function(N0, N1, t = 1) { l2 <- log(2*N0)
  P <- c(log(0.01*2*N0), log(0.1) - log(0.01), log(0.5) - log(0.1))/l2; p <- c(0.005, 0.05, 0.2); sum(P*(1 - p)^(2*N1*t)) }
C <- data.frame(case = c("1a harmonic 10000->5000", "1a hypergeom 10000->5000", "1a harmonic 10000->1000", "1a hypergeom 10000->1000",
                         "harmonic 1000->100", "hypergeom 1000->100 (survivors only)", "binomial 1000->100 (appendix 29%)",
                         "two-step 1000->100 (survivors + 1 generation)", "3-bin 1000->100", "stable N=1000 per generation (binomial)",
                         "pi 10000->1000 first generation"),
                value = 100*c(1 - H(9999)/H(19999), spec_loss_hyper(10000, 5000), 1 - H(1999)/H(19999), spec_loss_hyper(10000, 1000),
                              1 - H(199)/H(1999), spec_loss_hyper(1000, 100), spec_loss_binom(1000, 100), two_step(1000, 100),
                              three_bin(1000, 100), spec_loss_binom(1000, 1000), 1/2000))
C$value <- round(C$value, 2); print(C); fwrite(C, "tmp/b7_allele_loss_1a.csv")
## 3-bin formula used for Fig. S27 (M_inv_drift_population_loss): (1-p)^(2 N1 t) -> predicted loss FALLS with t
cat("Fig. S27 3-bin loss at N1=100, t=1,5,20:", round(sapply(c(1, 5, 20), function(t) three_bin(1e6, 100, t)), 3), "\n")

## ---- D. Singleton loss, critical Poisson branching process ----------------------------------------------------
q <- numeric(10); q[1] <- exp(-1); for (k in 2:10) q[k] <- exp(q[k-1] - 1)
D <- data.frame(t = 1:10, branching = round(q, 3), independent_generations = round(1 - (1 - exp(-1))^(1:10), 3))
print(D[c(1, 2, 10), ]); fwrite(D, "tmp/b7_singleton_loss.csv")

## ---- E. Scenario 2a F_ST algebra and gain 2a mixing: explicit construction --------------------------------------
E <- do.call(rbind, lapply(c(2, 4, 10, 100), function(k) do.call(rbind, lapply(c(0.05, 0.2, 0.5), function(F) {
  piT <- 1; piW <- (1 - F)*piT; piB <- (k*piT - piW)/(k - 1); x <- k/2
  piT2 <- piW/(k - x) + (k - x - 1)/(k - x)*piB
  m <- 2; piMix <- piW/m + (m - 1)/m*piB
  data.frame(k = k, Fst = F, x = x, loss_explicit = 1 - piT2/piT, loss_formula = F*x/((k - 1)*(k - x)),
             gain_mix2_explicit = piMix/piW - 1, gain_mix2_formula = (m - 1)/m*k*F/((k - 1)*(1 - F)), gain_full = F/(1 - F)) }))))
E[, 4:ncol(E)] <- round(E[, 4:ncol(E)], 5); print(head(E, 6)); fwrite(E, "tmp/b7_fst_algebra.csv")

## ---- F. GDAR / MAR numbers -----------------------------------------------------------------------------------
Fz <- data.frame(z = c(0.03, 0.05, 0.10, 0.26, 0.31, 0.45, 0.82),
                 pi_or_M_loss_at_50pct_area = round(100*(1 - 0.5^c(0.03, 0.05, 0.10, 0.26, 0.31, 0.45, 0.82)), 1),
                 area_loss_for_10pct = round(100*(1 - 0.9^(1/c(0.03, 0.05, 0.10, 0.26, 0.31, 0.45, 0.82))), 1),
                 area_loss_for_1.4pct = round(100*(1 - 0.986^(1/c(0.03, 0.05, 0.10, 0.26, 0.31, 0.45, 0.82))), 1))
print(Fz); fwrite(Fz, "tmp/b7_gdar_mar.csv")
## WFmoments edge table: species-wide vs per-deme short-term change by habitat loss (is within-deme pi affected?)
w <- fread("../WFmoments_approximation_table_edge_contraction.tsv")[avg_fst_nei < 0.5]
Wt <- w[, .(species_short = mean(`% short_term_species_wide_pi`) - 100, species_long = mean(`% long_term_species_wide_pi`) - 100,
            deme_short = mean(`% short_term_per-deme_pi`) - 100, deme_long = mean(`% long_term_per-deme_pi`) - 100,
            z_implied_short = log(mean(`% short_term_species_wide_pi`)/100)/log(1 - `% habitat loss`[1])), by = `% habitat loss`]
print(Wt); fwrite(Wt, "tmp/b7_wfmoments_edge_summary.csv")

## ---- G. Time dependence: log-uniform N1 average, linear vs log t ----------------------------------------------
tt <- 1:100; N1s <- 10^seq(2, 5, length.out = 400)
G <- rbind(
  data.frame(N0 = "X_N = 1", t = tt, loss = sapply(tt, function(t) mean(1 - exp(-t/(2*N1s))))),
  data.frame(N0 = "N0 = 1e5", t = tt, loss = sapply(tt, function(t) mean((1 - N1s/1e5)*(1 - exp(-t/(2*N1s)))))))
Gf <- do.call(rbind, lapply(split(G, G$N0), function(a) data.frame(N0 = a$N0[1],
  R2_t = summary(lm(loss ~ t, a))$r.squared, R2_logt = summary(lm(loss ~ log(t), a))$r.squared,
  R2_t_1to50 = summary(lm(loss ~ t, a[a$t <= 50, ]))$r.squared, R2_logt_1to50 = summary(lm(loss ~ log(t), a[a$t <= 50, ]))$r.squared)))
print(Gf); fwrite(Gf, "tmp/b7_time_dependence_loguniform.csv")

## ---- H. Exact expectation of rarefied AR vs He after a contraction (infinite alleles, coalescent of the sample) ----
## A sample of n_r gene copies taken t generations after N0 -> N1 has K_t ancestral lineages at the contraction
## (discrete WF: each lineage picks a parent among 2 N1 copies), and those K_t lineages are an equilibrium sample at N0,
## so E[alleles] = E[ sum_{i<K_t} theta/(theta+i) ] (Ewens). He_t = He_0 (1 - 1/2N1)^t (no new mutation in t << 2N0).
## New mutations during t generations add < 0.2% here and are ignored.
S <- function(k, th) if (k < 1) 0 else sum(th/(th + 0:(k - 1)))
ar_he <- function(N1, th, nr = 40, tmax = 50, reps = 20000) {
  K <- rep(nr, reps); res <- data.frame()
  S0 <- S(nr, th); Sv <- sapply(0:nr, S, th = th)
  for (t in 1:tmax) {
    K <- vapply(K, function(k) length(unique(sample.int(2*N1, k, replace = TRUE))), 1L)
    res <- rbind(res, data.frame(N1 = N1, theta = th, He0 = th/(1 + th), t = t,
                                 AR_loss = 100*(1 - mean(Sv[K + 1])/S0), He_loss = 100*(1 - (1 - 1/(2*N1))^t)))
  }
  res$ratio <- res$AR_loss/res$He_loss; res }
Hres <- do.call(rbind, lapply(c(100, 1000), function(N1) do.call(rbind, lapply(c(0.5, 1.5, 4), function(th) ar_he(N1, th)))))
sim17 <- fread("tmp/allele_time_dependence.csv")
Hcmp <- merge(Hres[Hres$theta == 1.5, c("N1", "t", "AR_loss", "He_loss")], sim17[, .(N1, t, AR_sim = AR_loss_mean, He_sim = He_loss_mean)], by = c("N1", "t"))
print(Hres[Hres$t %in% c(1, 2, 5, 10, 50), ], digits = 3)
print(Hcmp[Hcmp$t %in% c(1, 2, 5, 10, 20, 50), ], digits = 3)
Hfit <- do.call(rbind, lapply(split(Hres, list(Hres$N1, Hres$theta)), function(a) data.frame(N1 = a$N1[1], theta = a$theta[1],
  R2_t = summary(lm(AR_loss ~ t, a))$r.squared, R2_logt = summary(lm(AR_loss ~ log(t), a))$r.squared,
  ratio_t1 = a$ratio[a$t == 1], ratio_t10 = a$ratio[a$t == 10], ratio_t50 = a$ratio[a$t == 50])))
print(Hfit, digits = 3)
fwrite(Hres, "tmp/b7_rarefiedAR_vs_He_exact.csv"); fwrite(Hcmp, "tmp/b7_rarefiedAR_exact_vs_sim17.csv"); fwrite(Hfit, "tmp/b7_rarefiedAR_fit.csv")
## AR change in <= 2 generations: what contraction gives -2.8% AR (theta 1.5, n_r = 40)?
cat("AR loss at t=2 for N1 = 50,100,200,500 (theta=1.5):",
    round(sapply(c(50, 100, 200, 500), function(N1) tail(ar_he(N1, 1.5, tmax = 2, reps = 20000)$AR_loss, 1)), 2), "\n")

## ---- I. 'Most long-term loss within ~Ne/2 generations' --------------------------------------------------------
I <- data.frame(case = c("single pop, t = N1/2 (Ne = N1)", "single pop, t = N0/2 for N0->N0/2 (Ne = N0)", "single pop, t = 2 N1",
                         "single pop, t for 50% of long-term loss (in units of N1)", "Mualim 2026 worked example (79% at ~2,200 gen; 50% final)"),
                fraction_of_long_term_loss = c(1 - exp(-0.25), 1 - exp(-0.5), 1 - exp(-1), 2*log(2), (100 - 79)/(100 - 50)))
I$fraction_of_long_term_loss <- round(I$fraction_of_long_term_loss, 3); print(I); fwrite(I, "tmp/b7_lag_fraction.csv")

## ---- J. Gain 1b: doubling ------------------------------------------------------------------------------------
N0 <- 1000; J <- data.frame(t = c(1, 10, 50), gain_doubling = 100*(2 - 1)*(1 - (1 - 1/(2*2*N0))^c(1, 10, 50)),
                            approx_t_over_4N0 = 100*c(1, 10, 50)/(4*N0), loss_halving = 100*0.5*(1 - (1 - 1/(2*N0/2))^c(1, 10, 50)))
print(J); fwrite(J, "tmp/b7_gain_vs_loss.csv")
cat("done\n")
