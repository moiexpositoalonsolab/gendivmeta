## analysis-halves-audit.R  (2026-11-23)
## Audit of the statement "in the half of the dataset spanning two generations or fewer the pooled change is not distinguishable
## from zero or from sampling noise; the decline comes from the other half". Clean pi/He rows, loci-based SE, log response ratio.
## A estimators and split definitions; B contrast between halves; C era; D composition; E influence (leave one paper out).
## Output: tmp/halves_audit.csv (one row per check) and a printed summary.   Rscript analysis-halves-audit.R
suppressPackageStartupMessages({ library(MCMCglmm); library(coda); library(parallel) })
if (!file.exists("functions-gendivmeta.R")) setwd(here::here())
set.seed(20261123); NITT <- 60000; BURN <- 6000; THIN <- 27
d <- read.csv("tmp/dfpici_locise.csv", check.names = TRUE, stringsAsFactors = FALSE)
full <- read.csv("Supporting Data 3 (systematic review dataset)- Final Dataset.csv", check.names = TRUE, stringsAsFactors = FALSE)
x <- full[d$observation, ]; stopifnot(all(x$PaperID == d$PaperID))
d$early_year <- suppressWarnings(as.numeric(x$Early.Sampling.Year)); d$gen_length <- suppressWarnings(as.numeric(x$Gen.length)); d$years <- suppressWarnings(as.numeric(x$Interval))
w <- d[is.finite(d$Log.Change) & is.finite(d$SE.Log.Change) & d$SE.Log.Change > 0, ]; w$v <- w$SE.Log.Change^2; w$long <- as.integer(w$Gen.interval > 2)
bt <- function(b) 100 * (exp(b) - 1)
prior1 <- list(R = list(V = 1, nu = 0.002), G = list(G1 = list(V = 1, nu = 0.002)))
prior2 <- list(R = list(V = 1, nu = 0.002), G = list(G1 = list(V = 1, nu = 0.002), G2 = list(V = 1, nu = 0.002)))
out <- list(); add <- function(check, label, n, est, lo, hi, p = NA, note = "") out[[length(out) + 1]] <<- data.frame(check, label, n, est, lo, hi, p, note)
mc <- function(z, species = FALSE, fixed = Log.Change ~ 1) { z$PaperID <- factor(z$PaperID); z$Binomen.rotl <- factor(z$Binomen.rotl)
  MCMCglmm(fixed, random = if (species) ~PaperID + Binomen.rotl else ~PaperID, data = z, mev = z$v, prior = if (species) prior2 else prior1, nitt = NITT, burnin = BURN, thin = THIN, verbose = FALSE) }
summ <- function(s) { h <- HPDinterval(as.mcmc(s)); c(mean(s), h[1], h[2], 2 * min(mean(s > 0), mean(s < 0))) }
## DerSimonian-Laird random effects at the observation level with a paper-clustered sandwich SE (independent of MCMCglmm)
dl <- function(z) { wi <- 1 / z$v; mu0 <- sum(wi * z$Log.Change) / sum(wi); Q <- sum(wi * (z$Log.Change - mu0)^2); k <- nrow(z)
  tau2 <- max(0, (Q - (k - 1)) / (sum(wi) - sum(wi^2) / sum(wi))); ws <- 1 / (z$v + tau2); mu <- sum(ws * z$Log.Change) / sum(ws)
  cl <- tapply(ws * (z$Log.Change - mu), z$PaperID, sum); se <- sqrt(sum(cl^2)) / sum(ws); c(mu = mu, se = se, tau = sqrt(tau2)) }

## ---- A. estimators and split definitions ----
splits <- list("<=2 gen" = w$Gen.interval <= 2, ">2 gen" = w$Gen.interval > 2, "<2 gen" = w$Gen.interval < 2, ">=2 gen" = w$Gen.interval >= 2)
jobs <- c(lapply(names(splits), function(s) list(lab = s, sp = FALSE)), lapply(c("<=2 gen", ">2 gen"), function(s) list(lab = s, sp = TRUE)))
fits <- mclapply(jobs, function(j) { z <- w[splits[[j$lab]], ]; s <- summ(mc(z, species = j$sp)$Sol[, 1]); c(n = nrow(z), s) }, mc.cores = 6)
for (i in seq_along(jobs)) add(if (jobs[[i]]$sp) "A. MCMCglmm lnRR, paper + species" else "A. MCMCglmm lnRR, paper", jobs[[i]]$lab, fits[[i]][1], bt(fits[[i]][2]), bt(fits[[i]][3]), bt(fits[[i]][4]), fits[[i]][5])
for (s in c("<=2 gen", ">2 gen")) { z <- w[splits[[s]], ]; e <- dl(z)
  add("A. DerSimonian-Laird, paper-clustered SE", s, nrow(z), bt(e["mu"]), bt(e["mu"] - 1.96 * e["se"]), bt(e["mu"] + 1.96 * e["se"]), 2 * pnorm(-abs(e["mu"] / e["se"])), sprintf("tau = %.3f", e["tau"])) }
for (s in c("<=2 gen", ">2 gen")) { z <- d[if (s == "<=2 gen") d$Gen.interval <= 2 else d$Gen.interval > 2, ]; sp <- split(z$Log.Change, z$PaperID)
  b <- replicate(4000, median(unlist(sp[sample.int(length(sp), length(sp), TRUE)], use.names = FALSE)))
  add("A. unweighted median, paper bootstrap", s, nrow(z), bt(median(z$Log.Change)), bt(quantile(b, .025)), bt(quantile(b, .975)), mean(b >= 0)) }
for (s in c("<=2 gen", ">2 gen")) { z <- d[if (s == "<=2 gen") d$Gen.interval <= 2 else d$Gen.interval > 2, ]; sp <- split(z$Log.Change, z$PaperID)   # the noisiest estimator
  b <- replicate(4000, mean(unlist(sp[sample.int(length(sp), length(sp), TRUE)], use.names = FALSE)))
  add("A. unweighted mean, paper bootstrap", s, nrow(z), bt(mean(z$Log.Change)), bt(quantile(b, .025)), bt(quantile(b, .975)), mean(b >= 0)) }
p <- read.csv("tmp/ablation/pctchange_by_generation_piHe_locise.csv"); p <- p[p$split_type == "binary" & p$label %in% c("<=2 gen", ">2 gen"), ]
for (i in seq_len(nrow(p))) add("A. MCMCglmm percentage scale, paper (existing file)", p$label[i], p$N[i], p$mcmc_mean_pct[i], p$mcmc_lower_pct[i], p$mcmc_upper_pct[i], p$mcmc_pMCMC[i])

## ---- B. contrast between halves ----
m <- mc(w, fixed = Log.Change ~ long); s <- summ(m$Sol[, "long"]); add("B. contrast >2 minus <=2, MCMCglmm", "difference", nrow(w), bt(s[1]), bt(s[2]), bt(s[3]), s[4], "difference of log ratios, as percent")
e1 <- dl(w[w$long == 0, ]); e2 <- dl(w[w$long == 1, ]); df <- e2["mu"] - e1["mu"]; se <- sqrt(e1["se"]^2 + e2["se"]^2)
add("B. contrast >2 minus <=2, DL clustered", "difference", nrow(w), bt(df), bt(df - 1.96 * se), bt(df + 1.96 * se), 2 * pnorm(-abs(df / se)), "papers spanning both halves treated as independent")

## ---- C. era ----
wy <- w[is.finite(w$M.Year.Midpoint), ]; m <- mc(wy, fixed = Log.Change ~ long + M.Year.Midpoint)
s <- summ(m$Sol[, "long"]); add("C. contrast with sampling-year midpoint in the model", "difference", nrow(wy), bt(s[1]), bt(s[2]), bt(s[3]), s[4])
s <- summ(m$Sol[, "M.Year.Midpoint"]); add("C. year slope in that model (per year)", "slope", nrow(wy), bt(s[1]), bt(s[2]), bt(s[3]), s[4])
for (s in c(0, 1)) { z <- w[w$long == s, ]; add("C. first sample before 1990 (share of rows, %)", c("<=2 gen", ">2 gen")[s + 1], nrow(z), 100 * mean(z$early_year < 1990, na.rm = TRUE), NA, NA, NA, sprintf("median first-sample year %.0f", median(z$early_year, na.rm = TRUE))) }
z90 <- w[is.finite(w$early_year) & w$early_year >= 1990, ]; f90 <- mclapply(c(0, 1), function(s) { z <- z90[z90$long == s, ]; c(n = nrow(z), summ(mc(z)$Sol[, 1])) }, mc.cores = 2)
for (i in 1:2) add("C. first samples from 1990 on, MCMCglmm lnRR", c("<=2 gen", ">2 gen")[i], f90[[i]][1], bt(f90[[i]][2]), bt(f90[[i]][3]), bt(f90[[i]][4]), f90[[i]][5])

## ---- D. composition of the two halves ----
for (s in c(0, 1)) { z <- w[w$long == s, ]; lab <- c("<=2 gen", ">2 gen")[s + 1]
  add("D. median years between samples", lab, nrow(z), median(z$years, na.rm = TRUE), quantile(z$years, .25, na.rm = TRUE), quantile(z$years, .75, na.rm = TRUE))
  add("D. median generation length (years)", lab, nrow(z), median(z$gen_length, na.rm = TRUE), quantile(z$gen_length, .25, na.rm = TRUE), quantile(z$gen_length, .75, na.rm = TRUE))
  add("D. plants (share of rows, %)", lab, nrow(z), 100 * mean(z$Kingdom == "Plantae"), NA, NA, NA, paste(names(sort(table(z$Order), decreasing = TRUE))[1:4], collapse = ", "))
  add("D. median loci per row", lab, nrow(z), median(z$N.Loci, na.rm = TRUE), NA, NA); add("D. median individuals in first sample", lab, nrow(z), median(z$Early.Sample.N, na.rm = TRUE), NA, NA)
  add("D. median SE of the log ratio", lab, nrow(z), median(z$SE.Log.Change), NA, NA) }

## ---- E. influence: leave one paper out (DL estimator) ----
for (s in c(0, 1)) { z <- w[w$long == s, ]; lab <- c("<=2 gen", ">2 gen")[s + 1]; ps <- unique(z$PaperID)
  lo <- sapply(ps, function(pp) dl(z[z$PaperID != pp, ])["mu"]); full_e <- dl(z); zz <- sapply(ps, function(pp) { e <- dl(z[z$PaperID != pp, ]); e["mu"] / e["se"] })
  add("E. leave one paper out, range of DL estimates", lab, length(ps), bt(full_e["mu"]), bt(min(lo)), bt(max(lo)), NA, sprintf("least extreme |z| %.2f; papers %d", min(abs(zz)), length(ps))) }

res <- do.call(rbind, out); rownames(res) <- NULL; write.csv(res, "tmp/halves_audit.csv", row.names = FALSE)
options(width = 230); res$est <- round(res$est, 2); res$lo <- round(res$lo, 2); res$hi <- round(res$hi, 2); res$p <- signif(res$p, 2); print(res, row.names = FALSE)
