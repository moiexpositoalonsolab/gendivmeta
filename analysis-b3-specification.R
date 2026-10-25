# analysis-b3-specification.R
# Premise audit B3 (pooled estimators & meta-regression), 2026-10-25.
# Cheap specification tests on the clean pi/He (and AR/A) subsets:
#  - closed-form pooled estimators (arithmetic, trimmed, fixed-effect IV, DerSimonian-Laird RE)
#    and weight concentration;
#  - MCMCglmm intercepts under alternative random-effect structures (PaperID, + species),
#    priors (weak IG, parameter-expanded half-Cauchy), covariates (log2 generations,
#    within-subset median-centred year), a precision-effect (PET) moderator, trimming,
#    and the log response ratio;
#  - posterior residual variance under the "pfix"/"preg" priors (what "fixed-effect-like" means).
# mev = SE^2 with SE a true SE (SE.Percent.Change / SE.Log.Change). Seed 20261024.
# Output: tmp/b3_specification.csv
suppressPackageStartupMessages({library(MCMCglmm); library(parallel)})
setwd("/Users/moisesexpositoalonso/Google Drive/masterprojects/extinction/Response-GenDivMetaAnalysis/gendivmeta")

NITT <- 60000; BURN <- 10000; THIN <- 25

prep <- function(f) {
  d <- read.csv(f)
  d <- d[!is.na(d$Percent.Change) & !is.na(d$SE.Percent.Change) & d$SE.Percent.Change > 0, ]
  d$L.Gen <- log2(pmax(d$Gen.interval, 0.1)) - log2(median(pmax(d$Gen.interval, 0.1)))
  d$PaperID <- factor(d$PaperID); d$Binomen.rotl <- factor(d$Binomen.rotl)
  d
}
pi <- prep("tmp/dfpici.csv"); ar <- prep("tmp/dfmci.csv")
# Sensitivity: compute_diversity_change() converts Error.Type "SD" with the number of INDIVIDUALS
# (SE = SD/sqrt(n)); if the reported SD is the among-locus SD, the SE of mean He is SD/sqrt(L).
raw <- read.csv("tmp/d.csv")
addL <- function(d) {
  m <- raw[match(d$observation, raw$observation), ]
  sdrow <- m$Error.Type == "SD" & !is.na(m$N.Loci) & m$N.Loci > 0
  eS <- ifelse(sdrow, as.numeric(m$Early.Error) / sqrt(m$N.Loci), NA)
  rS <- ifelse(sdrow, as.numeric(m$Recent.Error) / sqrt(m$N.Loci), NA)
  alt <- 100 * sqrt(eS^2 + rS^2) / m$Early.Diversity
  d$SE.Pct.L <- ifelse(sdrow & !is.na(alt) & alt > 0, alt, d$SE.Percent.Change)
  d$ErrType <- m$Error.Type
  d
}
pi <- addL(pi); ar <- addL(ar)

## ---------- closed-form estimators ----------
closed <- function(d, y, se, tag) {
  yy <- d[[y]]; ss <- d[[se]]; ok <- !is.na(yy) & !is.na(ss) & ss > 0; yy <- yy[ok]; ss <- ss[ok]
  w <- 1 / ss^2; fe <- sum(w * yy) / sum(w); fese <- sqrt(1 / sum(w))
  Q <- sum(w * (yy - fe)^2); k <- length(yy)
  tau2 <- max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w)))
  I2 <- max(0, (Q - (k - 1)) / Q)
  wr <- 1 / (ss^2 + tau2); re <- sum(wr * yy) / sum(wr); rese <- sqrt(1 / sum(wr))
  ow <- sort(w / sum(w), decreasing = TRUE)
  # Egger-type PET: weighted regression of y on SE (FE weights); intercept = effect at SE -> 0
  pet <- summary(lm(yy ~ ss, weights = w))$coefficients
  petre <- summary(lm(yy ~ ss, weights = wr))$coefficients
  rbind(
    data.frame(subset = tag, scale = y, model = "arithmetic mean", center = mean(yy), lower = mean(yy) - 1.96 * sd(yy) / sqrt(k), upper = mean(yy) + 1.96 * sd(yy) / sqrt(k), n = k, note = ""),
    data.frame(subset = tag, scale = y, model = "fixed-effect inverse-variance", center = fe, lower = fe - 1.96 * fese, upper = fe + 1.96 * fese, n = k,
               note = sprintf("top 1 obs = %.1f%% of weight; top 10 = %.1f%%; top 1%% of obs = %.1f%%", 100 * ow[1], 100 * sum(ow[1:10]), 100 * sum(ow[1:ceiling(k / 100)]))),
    data.frame(subset = tag, scale = y, model = "DerSimonian-Laird random-effects (obs level)", center = re, lower = re - 1.96 * rese, upper = re + 1.96 * rese, n = k,
               note = sprintf("tau2 = %.4g; I2 = %.3f; Q = %.0f on %d df", tau2, I2, Q, k - 1)),
    data.frame(subset = tag, scale = y, model = "PET (FE-weighted y ~ SE), intercept", center = pet[1, 1], lower = pet[1, 1] - 1.96 * pet[1, 2], upper = pet[1, 1] + 1.96 * pet[1, 2], n = k,
               note = sprintf("SE slope %.3f (t = %.1f)", pet[2, 1], pet[2, 3])),
    data.frame(subset = tag, scale = y, model = "PET (DL-RE-weighted y ~ SE), intercept", center = petre[1, 1], lower = petre[1, 1] - 1.96 * petre[1, 2], upper = petre[1, 1] + 1.96 * petre[1, 2], n = k,
               note = sprintf("SE slope %.3f (t = %.1f)", petre[2, 1], petre[2, 3]))
  )
}
trim <- function(d) d[abs(d$Percent.Change) < 200, ]
cf <- rbind(closed(pi, "Percent.Change", "SE.Percent.Change", "clean pi/He"),
            closed(trim(pi), "Percent.Change", "SE.Percent.Change", "clean pi/He |%|<200"),
            closed(pi, "Log.Change", "SE.Log.Change", "clean pi/He"),
            closed(ar, "Percent.Change", "SE.Percent.Change", "clean AR/A"),
            closed(pi, "Percent.Change", "SE.Pct.L", "clean pi/He, SD rows SE = SD/sqrt(L)"))
lr <- cf$scale == "Log.Change"; for (k in c("center", "lower", "upper")) cf[[k]][lr] <- 100 * (exp(cf[[k]][lr]) - 1)
cf$pMCMC <- NA; cf$DIC <- NA; cf$units_var <- NA; cf$paper_var <- NA; cf$species_var <- NA

## ---------- MCMCglmm specifications ----------
weakG <- function(k) setNames(lapply(1:k, function(i) list(V = 1, nu = 0.002)), paste0("G", 1:k))
pxG <- function(k, aV) setNames(lapply(1:k, function(i) list(V = 1, nu = 1, alpha.mu = 0, alpha.V = aV)), paste0("G", 1:k))
pweak <- function(k) if (k == 0) list(R = list(V = 1, nu = 0.002)) else list(R = list(V = 1, nu = 0.002), G = weakG(k))
ppx <- function(k, aV) list(R = list(V = 1, nu = 0.002), G = pxG(k, aV))
pfix <- function(k) if (k == 0) list(R = list(V = 1e-4, nu = 100)) else list(R = list(V = 1e-4, nu = 100), G = setNames(lapply(1:k, function(i) list(V = 1e-5, nu = 100)), paste0("G", 1:k)))
preg <- function(k) if (k == 0) list(R = list(V = 1e-4, nu = 10)) else list(R = list(V = 1e-4, nu = 10), G = setNames(lapply(1:k, function(i) list(V = 1e-4, nu = 10)), paste0("G", 1:k)))

specs <- list(
  list(id = "S01", data = "pi", y = "Percent.Change", se = "SE.Percent.Change", fix = "1", re = "PaperID", pr = pweak(1), desc = "m2 reproduction: ~1 | PaperID, weak prior"),
  list(id = "S02", data = "pi", y = "Percent.Change", se = "SE.Percent.Change", fix = "1", re = "PaperID + Binomen.rotl", pr = pweak(2), desc = "~1 | PaperID + species, weak prior"),
  list(id = "S03", data = "pi", y = "Percent.Change", se = "SE.Percent.Change", fix = "1", re = "PaperID + Binomen.rotl", pr = ppx(2, 1000), desc = "~1 | PaperID + species, parameter-expanded half-Cauchy (scale 31.6)"),
  list(id = "S04", data = "pi", y = "Percent.Change", se = "SE.Percent.Change", fix = "L.Gen", re = "PaperID + Binomen.rotl", pr = pweak(2), desc = "~log2 gen (median-centred) | PaperID + species"),
  list(id = "S05", data = "pi", y = "Percent.Change", se = "SE.Percent.Change", fix = "L.Gen + M.Year.Midpoint", re = "PaperID + Binomen.rotl", pr = pweak(2), desc = "~log2 gen + year (both within-subset median-centred) | PaperID + species"),
  list(id = "S06", data = "pi", y = "Percent.Change", se = "SE.Percent.Change", fix = "L.Gen + M.Year.Midpoint", re = "PaperID", pr = pweak(1), desc = "~log2 gen + year (median-centred) | PaperID"),
  list(id = "S07", data = "pi", y = "Percent.Change", se = "SE.Percent.Change", fix = "SE.Percent.Change", re = "PaperID + Binomen.rotl", pr = pweak(2), desc = "PET: ~SE | PaperID + species (intercept = effect at SE 0)"),
  list(id = "S08", data = "pitrim", y = "Percent.Change", se = "SE.Percent.Change", fix = "1", re = "PaperID + Binomen.rotl", pr = pweak(2), desc = "~1 | PaperID + species, |%|<200"),
  list(id = "S09", data = "pi", y = "Log.Change", se = "SE.Log.Change", fix = "1", re = "PaperID + Binomen.rotl", pr = pweak(2), desc = "lnRR ~1 | PaperID + species (center back-transformed to %)"),
  list(id = "S10", data = "pi", y = "Log.Change", se = "SE.Log.Change", fix = "L.Gen + M.Year.Midpoint", re = "PaperID + Binomen.rotl", pr = pweak(2), desc = "lnRR ~log2 gen + year | PaperID + species (back-transformed)"),
  list(id = "S11", data = "pi", y = "Percent.Change", se = "SE.Percent.Change", fix = "1", re = NULL, pr = pfix(0), desc = "m1_pfix: ~1, no G, R V=1e-4 nu=100"),
  list(id = "S12", data = "pi", y = "Percent.Change", se = "SE.Percent.Change", fix = "1", re = NULL, pr = preg(0), desc = "m1_preg: ~1, no G, R V=1e-4 nu=10"),
  list(id = "S13", data = "pi", y = "Percent.Change", se = "SE.Percent.Change", fix = "1", re = NULL, pr = pweak(0), desc = "m1_pweak: ~1, no G, weak R"),
  list(id = "S14", data = "pi", y = "Percent.Change", se = "SE.Percent.Change", fix = "1", re = "PaperID", pr = pfix(1), desc = "m2_pfix: ~1 | PaperID, fixed-like"),
  list(id = "S15", data = "ar", y = "Percent.Change", se = "SE.Percent.Change", fix = "1", re = "PaperID + Binomen.rotl", pr = pweak(2), desc = "AR/A ~1 | PaperID + species, weak prior"),
  list(id = "S16", data = "ar", y = "Percent.Change", se = "SE.Percent.Change", fix = "L.Gen + M.Year.Midpoint", re = "PaperID + Binomen.rotl", pr = pweak(2), desc = "AR/A ~log2 gen + year | PaperID + species"),
  list(id = "S18", data = "pi", y = "Log.Change", se = "SE.Log.Change", fix = "1", re = "PaperID + Binomen.rotl", pr = ppx(2, 1), desc = "lnRR ~1 | PaperID + species, parameter-expanded half-Cauchy (scale 1) [candidate pre-registered primary]"),
  list(id = "S19", data = "pi", y = "Percent.Change", se = "SE.Pct.L", fix = "1", re = "PaperID", pr = pweak(1), desc = "m2 with SD-row SE = SD/sqrt(L)"),
  list(id = "S20", data = "pi", y = "Percent.Change", se = "SE.Pct.L", fix = "1", re = NULL, pr = pfix(0), desc = "m1_pfix (fixed effect) with SD-row SE = SD/sqrt(L)"),
  list(id = "S21", data = "pi", y = "Percent.Change", se = "SE.Percent.Change", fix = "1", re = "PaperID", pr = preg(1), desc = "m2_preg: ~1 | PaperID, R and G V=1e-4 nu=10"),
  list(id = "S22", data = "pi", y = "Percent.Change", se = "SE.Percent.Change", fix = "M.Year.Midpoint + M.Gen.interval", re = "PaperID", pr = pweak(1), desc = "mshaw2_pweak reproduction (median-centred year + linear gen) | PaperID"),
  list(id = "S23", data = "pi", y = "Percent.Change", se = "SE.Percent.Change", fix = "Z.Year.Midpoint + Z.Gen.interval", re = "PaperID", pr = pweak(1), desc = "mshaw1_pweak reproduction (full-dataset Z-scores) | PaperID"),
  list(id = "S24", data = "pi", y = "Percent.Change", se = "SE.Percent.Change", fix = "L.Yrs + M.Year.Midpoint", re = "PaperID + Binomen.rotl", pr = pweak(2), desc = "~log2 years-between-samples + year midpoint (era) | PaperID + species"),
  list(id = "S25", data = "pi", y = "Percent.Change", se = "SE.Percent.Change", fix = "L.Yrs", re = "PaperID + Binomen.rotl", pr = pweak(2), desc = "~log2 years-between-samples | PaperID + species"),
  list(id = "S26", data = "pi", y = "HedgesG", se = "gse", fix = "1", re = "PaperID + Binomen.rotl", pr = pweak(2), desc = "g ~1 | PaperID + species (mev = HedgesG.err)"),
  list(id = "S27", data = "all", y = "HedgesG", se = "gse", fix = "Z.Year.Midpoint + Z.Gen.interval", re = "PaperID + Binomen.rotl", pr = pweak(2), desc = "ALL DATA g: Shaw spec + species RE (mev = HedgesG.err)"),
  list(id = "S28", data = "all", y = "HedgesG", se = "gse", fix = "Z.Year.Midpoint + Z.Gen.interval", re = "PaperID + Binomen.rotl", pr = ppx(2, 1), desc = "ALL DATA g: Shaw spec + species RE, parameter-expanded prior"),
  list(id = "S17", data = "pi", y = "Percent.Change", se = "SE.Percent.Change", fix = "M.Year.Midpoint", re = "PaperID + Binomen.rotl", pr = pweak(2), desc = "~year (median-centred) only | PaperID + species")
)
pi$L.Yrs <- log2(pmax(pi$Interval, 1)) - log2(median(pmax(pi$Interval, 1)))
pi$gse <- sqrt(pi$HedgesG.err)
alld <- read.csv("tmp/d.csv"); alld <- alld[!is.na(alld$HedgesG) & !is.na(alld$HedgesG.err) & alld$HedgesG.err > 0, ]
alld$gse <- sqrt(alld$HedgesG.err); alld$PaperID <- factor(alld$PaperID); alld$Binomen.rotl <- factor(alld$Binomen.rotl)
dl <- list(pi = pi, pitrim = trim(pi), ar = ar, all = alld)

fit1 <- function(s) {
  set.seed(20261024 + as.integer(sub("S", "", s$id)))
  d <- dl[[s$data]]; d$y <- d[[s$y]]; d$v <- d[[s$se]]^2
  d <- d[!is.na(d$y) & !is.na(d$v), ]
  args <- list(fixed = as.formula(paste("y ~", s$fix)), data = d, mev = d$v, prior = s$pr,
               nitt = NITT, burnin = BURN, thin = THIN, verbose = FALSE)
  if (!is.null(s$re)) args$random <- as.formula(paste("~", s$re))
  m <- do.call(MCMCglmm, args)
  b <- m$Sol[, 1]; h <- HPDinterval(b)
  back <- s$y == "Log.Change"
  tr <- function(x) if (back) 100 * (exp(x) - 1) else x
  vc <- colMeans(m$VCV)
  slopes <- if (ncol(m$Sol) > 1) paste(sprintf("%s %.3f [%.3f, %.3f]", colnames(m$Sol)[-1], colMeans(m$Sol[, -1, drop = FALSE]),
                                               HPDinterval(m$Sol[, -1, drop = FALSE])[, 1], HPDinterval(m$Sol[, -1, drop = FALSE])[, 2]), collapse = "; ") else ""
  data.frame(subset = s$data, scale = s$y, model = paste(s$id, s$desc), center = tr(mean(b)), lower = tr(h[1]), upper = tr(h[2]), n = nrow(d),
             note = slopes, pMCMC = 2 * min(mean(b < 0), mean(b > 0)), DIC = m$DIC,
             units_var = vc["units"], paper_var = if ("PaperID" %in% names(vc)) vc["PaperID"] else NA,
             species_var = if ("Binomen.rotl" %in% names(vc)) vc["Binomen.rotl"] else NA)
}
res <- mclapply(specs, function(s) tryCatch(fit1(s), error = function(e) data.frame(subset = s$data, scale = s$y, model = paste(s$id, s$desc, "FAILED:", conditionMessage(e)), center = NA, lower = NA, upper = NA, n = NA, note = "", pMCMC = NA, DIC = NA, units_var = NA, paper_var = NA, species_var = NA)),
                mc.cores = 8)
out <- rbind(cf, do.call(rbind, res))
rownames(out) <- NULL
write.csv(out, "tmp/b3_specification.csv", row.names = FALSE)
print(out[, c("subset", "scale", "model", "center", "lower", "upper", "pMCMC", "DIC", "units_var", "paper_var", "species_var")], digits = 3)
cat("\n"); print(out$note)
