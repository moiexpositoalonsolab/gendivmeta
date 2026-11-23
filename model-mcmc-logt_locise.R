## model-mcmc-logt_locise.R (E0, 2026-10-25): copy of model-mcmc-logt.R, percent models only, loci-based SE inputs, _locise outputs, 2 cores.
## model-mcmc-logt.R — log(generation-interval) meta-regressions (PI request 2026-10-25, agent Q3)
## Fits Shaw-style MCMCglmm models with the generation interval entered as log2(t) centred at the
## median (L.Gen) instead of linear t (M.Gen.interval / Z.Gen.interval), and refits the linear
## counterparts with identical settings so DIC is comparable within a prior family.
## mev = SE^2 with SE = SE.Percent.Change (% change) or sqrt(HedgesG.err) (Hedges' g; HedgesG.err is the variance).
## Run from gendivmeta/:  Rscript model-mcmc-logt.R
suppressPackageStartupMessages({library(dplyr); library(MCMCglmm); library(parallel); library(ggplot2)})
source("functions-gendivmeta.R"); source("functions-gendivmeta-locise.R")  # E0
NITT <- 60000; BURN <- 6000; THIN <- 20   # modest (model-mcmc.R used nitt = 100000, default burnin/thin)
CORES <- 2

d      <- read.csv("tmp/d.csv", check.names = TRUE)
dfpici <- read.csv("tmp/dfpici_locise.csv", check.names = TRUE)
dfmci  <- read.csv("tmp/dfmci_locise.csv", check.names = TRUE)
## all-data percent change (same construction as the clean subsets: compute_diversity_change)
dp <- compute_diversity_change_locise(d)
for (col in c("PaperID","Gen.interval","Z.Year.Midpoint","HedgesG","HedgesG.err")) if (!col %in% names(dp)) dp[[col]] <- d[[col]]
dp <- dp[is.finite(dp$Percent.Change) & is.finite(dp$SE.Percent.Change) & dp$SE.Percent.Change > 0 & abs(dp$Percent.Change) < 200, ]

prep <- function(df) {
  df$Gen.interval <- as.numeric(df$Gen.interval)
  n_na  <- sum(is.na(df$Gen.interval)); n_clip <- sum(df$Gen.interval < 0.1, na.rm = TRUE)
  df <- df[!is.na(df$Gen.interval), ]
  g <- pmax(df$Gen.interval, 0.1)
  med <- median(df$Gen.interval)
  df$L.Gen <- log2(g) - log2(med)                    # 0 at the median interval; slope = change per doubling
  df$M.Gen.interval <- df$Gen.interval - med          # linear, median-centred (as in the supplement)
  if (!"Z.Gen.interval" %in% names(df) || all(is.na(df$Z.Gen.interval)))
    df$Z.Gen.interval <- (df$Gen.interval - mean(df$Gen.interval)) / sd(df$Gen.interval)
  if (!"HedgesG.se" %in% names(df)) df$HedgesG.se <- sqrt(as.numeric(df$HedgesG.err))
  if (!"M.Year.Midpoint" %in% names(df) || all(is.na(df$M.Year.Midpoint))) {
    ym <- if ("Year.Midpoint" %in% names(df)) as.numeric(df$Year.Midpoint) else NA
    df$M.Year.Midpoint <- ym - median(ym, na.rm = TRUE) }
  attr(df, "year_mean_minus_median") <- if ("Year.Midpoint" %in% names(df)) mean(as.numeric(df$Year.Midpoint), na.rm=TRUE) - median(as.numeric(df$Year.Midpoint), na.rm=TRUE) else NA
  attr(df, "n_na") <- n_na; attr(df, "n_clip") <- n_clip; attr(df, "median_gen") <- med
  df
}
sets <- list(piHe = prep(dfpici), ARA = prep(dfmci), all = prep(dp))

priors <- list(
  pweak = list(R = list(V = 1, nu = 0.002), G = list(G1 = list(V = 1, nu = 0.002))),
  pfix  = list(R = list(V = 1e-4, nu = 100), G = list(G1 = list(V = 1e-5, nu = 100))))
specs <- list(
  log_gen      = "L.Gen",
  log_full     = "Z.Year.Midpoint + L.Gen",
  lin_gen_M    = "M.Gen.interval",
  lin_full_M   = "Z.Year.Midpoint + M.Gen.interval",
  lin_full_Z   = "Z.Year.Midpoint + Z.Gen.interval",
  log_full_M   = "M.Year.Midpoint + L.Gen",
  lin_full_MM  = "M.Year.Midpoint + M.Gen.interval")
responses <- list(pct = c("Percent.Change", "SE.Percent.Change"), hedge = c("HedgesG", "HedgesG.se"))

grid <- expand.grid(set = names(sets), resp = names(responses), prior = names(priors), spec = names(specs),
                    stringsAsFactors = FALSE)
grid <- grid[!(grid$set == "all" & grid$resp == "pct" & grid$prior == "pfix"), ]   # save time: all-data % only with pweak
grid <- grid[grid$resp == "pct", ]   # E0: percent-change models only
cat(sprintf("Fitting %d models (nitt %d, burnin %d, thin %d) on %d cores\n", nrow(grid), NITT, BURN, THIN, CORES))

fit_one <- function(i) {
  g <- grid[i, ]; df <- sets[[g$set]]; r <- responses[[g$resp]]; fe <- specs[[g$spec]]
  set.seed(20261024 + i)
  m <- tryCatch(metamcmc(df, variable = r[1], se = r[2], fixed_effects = fe,
                         random_effects = c("PaperID"), prior = priors[[g$prior]],
                         nitt = NITT, burnin = BURN, thin = THIN),
                error = function(e) structure(list(msg = conditionMessage(e)), class = "fiterror"))
  slope_term <- if (grepl("L.Gen", fe)) "L.Gen" else if (grepl("Z.Gen", fe)) "Z.Gen.interval" else "M.Gen.interval"
  year_term  <- if (grepl("Z.Year", fe)) "Z.Year.Midpoint" else if (grepl("M.Year", fe)) "M.Year.Midpoint" else NA_character_
  out <- data.frame(g, N = nrow(df), error = FALSE, err_msg = NA_character_, DIC = NA_real_,
                    intercept = NA_real_, int_lo = NA_real_, int_hi = NA_real_, int_pMCMC = NA_real_,
                    slope = NA_real_, slope_lo = NA_real_, slope_hi = NA_real_, slope_pMCMC = NA_real_,
                    slope_term = slope_term, year_term = year_term, year_slope = NA_real_, year_pMCMC = NA_real_,
                    median_gen = attr(df, "median_gen"), n_clip = attr(df, "n_clip"), n_na_gen = attr(df, "n_na"),
                    stringsAsFactors = FALSE)
  if (inherits(m, "fiterror")) { out$error <- TRUE; out$err_msg <- m$msg; return(out) }
  s <- summary(m)$solutions; sol <- as.data.frame(s)
  pick <- function(term, col) if (term %in% rownames(sol)) sol[term, col] else NA_real_
  out$DIC <- m$DIC
  out$intercept <- pick("(Intercept)", "post.mean"); out$int_lo <- pick("(Intercept)", "l-95% CI")
  out$int_hi <- pick("(Intercept)", "u-95% CI"); out$int_pMCMC <- pick("(Intercept)", "pMCMC")
  out$slope <- pick(slope_term, "post.mean"); out$slope_lo <- pick(slope_term, "l-95% CI")
  out$slope_hi <- pick(slope_term, "u-95% CI"); out$slope_pMCMC <- pick(slope_term, "pMCMC")
  if (!is.na(year_term)) { out$year_slope <- pick(year_term, "post.mean"); out$year_pMCMC <- pick(year_term, "pMCMC") }
  out
}
t0 <- Sys.time()
res <- dplyr::bind_rows(mclapply(seq_len(nrow(grid)), fit_one, mc.cores = CORES))
if (any(res$error)) print(res[res$error, c("set","resp","prior","spec","err_msg")])
cat(sprintf("done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
res$intercept_label <- ifelse(grepl("Z", res$spec), "intercept at mean (Z-scored) covariates", "intercept at median covariates")
for (s in unique(res$set)) for (r in unique(res$resp)) {
  sub <- res[res$set == s & res$resp == r, ]
  if (nrow(sub)) write.csv(sub, sprintf("tmp/metareg_model_results_logt_%s_%s_locise.csv", r, s), row.names = FALSE)
}
write.csv(res, "tmp/metareg_model_results_logt_ALL_locise.csv", row.names = FALSE)

## ---- predictions on a generation grid (pweak, PaperID; log_gen vs lin_gen_M) ----
tgrid <- c(1, 2, 5, 10, 20, 50)
pred <- do.call(rbind, lapply(c("piHe", "ARA"), function(s) {
  med <- attr(sets[[s]], "median_gen")
  do.call(rbind, lapply(c("log_gen", "lin_gen_M"), function(sp) {
    r <- res[res$set == s & res$resp == "pct" & res$prior == "pweak" & res$spec == sp, ]
    if (!nrow(r) || isTRUE(r$error)) return(NULL)
    x <- if (sp == "log_gen") log2(tgrid) - log2(med) else tgrid - med
    data.frame(set = s, model = sp, t = tgrid, fit = r$intercept + r$slope * x)
  }))
}))
write.csv(pred, "tmp/logt_predictions_locise.csv", row.names = FALSE)

## ---- binned empirical means ----
bins <- c(-Inf, 1, 2, 5, 10, 20, Inf); labs <- c("<=1", "1-2", "2-5", "5-10", "10-20", ">20")
binned <- do.call(rbind, lapply(c("piHe", "ARA"), function(s) {
  df <- sets[[s]]; df$bin <- cut(df$Gen.interval, bins, labels = labs)
  df %>% filter(is.finite(Percent.Change), abs(Percent.Change) < 200) %>% group_by(bin) %>%
    summarise(n = n(), mean = mean(Percent.Change), se = sd(Percent.Change)/sqrt(n()),
              lo = mean - 1.96*se, hi = mean + 1.96*se, t_mid = exp(mean(log(pmax(Gen.interval, 0.1)))), .groups = "drop") %>%
    mutate(set = s)
}))
write.csv(binned, "tmp/logt_binned_means_locise.csv", row.names = FALSE)

## ---- theory: expected loss under heterogeneous N ----
tt <- exp(seq(log(0.5), log(100), length.out = 60))
N1 <- 10^seq(2, 5, length.out = 400)        # log-uniform
EX_free <- sapply(tt, function(t) mean(1 - (1 - 1/(2*N1))^t))
EX_mut  <- sapply(tt, function(t) mean((1 - 0.5) * (1 - exp(-t/(2*N1)))))   # N1/N0 = 0.5
theory <- data.frame(t = tt, EX_free = 100*EX_free, EX_mut = 100*EX_mut)
r2 <- function(y, x) summary(lm(y ~ x))$r.squared
theory_fit <- data.frame(model = c("mutation-free", "with mutation (N1/N0 = 0.5)"),
                         R2_linear_t = c(r2(theory$EX_free, tt), r2(theory$EX_mut, tt)),
                         R2_log_t = c(r2(theory$EX_free, log(tt)), r2(theory$EX_mut, log(tt))),
                         EX_t1 = c(theory$EX_free[which.min(abs(tt-1))], theory$EX_mut[which.min(abs(tt-1))]),
                         EX_t10 = c(theory$EX_free[which.min(abs(tt-10))], theory$EX_mut[which.min(abs(tt-10))]),
                         EX_t100 = c(theory$EX_free[which.min(abs(tt-100))], theory$EX_mut[which.min(abs(tt-100))]))
write.csv(theory, "tmp/logt_theory_curve_locise.csv", row.names = FALSE)
write.csv(theory_fit, "tmp/logt_theory_fit_locise.csv", row.names = FALSE)
print(theory_fit)

## ---- figure ----
lab_set <- c(piHe = "pi / He (clean)", ARA = "AR / A (clean)")
binned$set_lab <- lab_set[binned$set]; pred$set_lab <- lab_set[pred$set]
pred$model <- factor(pred$model, levels = c("log_gen", "lin_gen_M"), labels = c("log2(t) model", "linear-t model"))
p <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_errorbar(data = binned, aes(x = t_mid, ymin = lo, ymax = hi), width = 0.05, colour = "grey30") +
  geom_point(data = binned, aes(x = t_mid, y = mean, size = n), colour = "grey30") +
  geom_line(data = pred, aes(x = t, y = fit, colour = model, linetype = model), linewidth = 0.8) +
  scale_x_log10(breaks = c(0.5, 1, 2, 5, 10, 20, 50)) +
  scale_colour_manual(values = c("navy", "firebrick")) +
  facet_wrap(~ set_lab) +
  labs(x = "Generations between samples (log scale)", y = "Mean percent change in diversity",
       colour = NULL, linetype = NULL, size = "n") +
  theme_minimal(base_family = "Times New Roman") + theme(legend.position = "bottom")
cat("figure made by /tmp/q3_fig.R
")
cat("wrote outputs\n")
print(res[res$resp == "pct" & res$prior == "pweak", c("set","spec","N","DIC","intercept","int_lo","int_hi","int_pMCMC","slope","slope_lo","slope_hi","slope_pMCMC")], digits = 3)
