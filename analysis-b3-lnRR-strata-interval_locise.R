## Log-response-ratio (lnRR) counterparts of the main-text percentage-scale numbers, on the clean pi/He rows
## with loci-based SE (tmp/dfpici_locise.csv; SE.Log.Change = sqrt((SE_r/Recent)^2 + (SE_e/Early)^2)).
## (1) primary lnRR ~ 1 | PaperID, weak prior, two chains of 250,000 (as the percentage primary); (2) the same model by
## generation stratum (<=1, 1-2, 2-10, >10; nitt 1e5 as analysis-e3-heterogeneity.R); (3) interval models L.Gen and
## M.Year.Midpoint + L.Gen (as model-mcmc-logt_locise.R, nitt 60000); (4) unweighted geometric means.
## All estimates back-transformed to percent: 100*(exp(b)-1). Output: tmp/b3_lnRR_strata_interval_locise.csv
suppressPackageStartupMessages({library(MCMCglmm); library(coda)})
set.seed(20261118)
d <- read.csv("tmp/dfpici_locise.csv", check.names = TRUE)
need <- c("Log.Change","SE.Log.Change","PaperID","Gen.interval")
stopifnot(all(need %in% names(d)))
yr <- if ("M.Year.Midpoint" %in% names(d)) d$M.Year.Midpoint else if ("Year.Midpoint" %in% names(d)) as.numeric(d$Year.Midpoint) - median(as.numeric(d$Year.Midpoint), na.rm=TRUE) else NA
d$M.Year.Midpoint <- yr
cat("rows", nrow(d), "; year available:", !all(is.na(yr)), "\n")
gm_all <- 100*(exp(mean(d$Log.Change, na.rm=TRUE))-1); n_all <- sum(is.finite(d$Log.Change))
w <- d[is.finite(d$Log.Change) & is.finite(d$SE.Log.Change) & d$SE.Log.Change > 0, ]
w$PaperID <- factor(w$PaperID); w$v <- w$SE.Log.Change^2
gm_w <- 100*(exp(mean(w$Log.Change))-1)
prior <- list(R = list(V = 1, nu = 0.002), G = list(G1 = list(V = 1, nu = 0.002)))
bt <- function(x) 100*(exp(x)-1)
row <- function(label, m, n, extra = "") {
  b <- m$Sol[, "(Intercept)"]; h <- HPDinterval(as.mcmc(b))
  sl <- if (ncol(m$Sol) > 1) { s <- m$Sol[, 2]; hs <- HPDinterval(as.mcmc(s)); c(mean(s), hs[1], hs[2], 2*min(mean(s>0), mean(s<0))) } else c(NA,NA,NA,NA)
  yrs <- if (ncol(m$Sol) > 2) { s <- m$Sol[, 3]; c(mean(s), 2*min(mean(s>0), mean(s<0))) } else c(NA,NA)
  data.frame(label = label, n = n, center_pct = bt(mean(b)), lo_pct = bt(h[1]), hi_pct = bt(h[2]), pMCMC = 2*min(mean(b>0), mean(b<0)),
             raw_center = mean(b), ess = effectiveSize(as.mcmc(b)), slope = sl[1], slope_lo = sl[2], slope_hi = sl[3], slope_pMCMC = sl[4],
             year_slope = yrs[1], year_pMCMC = yrs[2], note = extra)
}
out <- list()
## (1) primary, two chains
t0 <- Sys.time()
ch <- lapply(1:2, function(i) MCMCglmm(Log.Change ~ 1, random = ~PaperID, data = w, mev = w$v, prior = prior, nitt = 250000, burnin = 50000, thin = 100, verbose = FALSE))
gr <- gelman.diag(mcmc.list(lapply(ch, function(m) as.mcmc(m$Sol[, "(Intercept)"]))))$psrf[1]
b <- c(ch[[1]]$Sol[, 1], ch[[2]]$Sol[, 1]); h <- HPDinterval(as.mcmc(b))
out[[1]] <- data.frame(label = "primary lnRR ~1 | PaperID, weak prior, 2 x 250k", n = nrow(w), center_pct = bt(mean(b)), lo_pct = bt(h[1]), hi_pct = bt(h[2]),
  pMCMC = 2*min(mean(b>0), mean(b<0)), raw_center = mean(b), ess = effectiveSize(as.mcmc(b)), slope=NA, slope_lo=NA, slope_hi=NA, slope_pMCMC=NA, year_slope=NA, year_pMCMC=NA,
  note = sprintf("Gelman-Rubin %.3f; %.1f min", gr, as.numeric(difftime(Sys.time(), t0, units="mins"))))
cat("primary done\n"); print(out[[1]][, 1:6])
## (2) strata
w$stratum <- cut(w$Gen.interval, c(-Inf, 1, 2, 10, Inf), labels = c("<=1 gen", "1-2 gen", "2-10 gen", ">10 gen"))
for (s in levels(w$stratum)) {
  z <- droplevels(w[!is.na(w$stratum) & w$stratum == s, ])
  m <- MCMCglmm(Log.Change ~ 1, random = ~PaperID, data = z, mev = z$v, prior = prior, nitt = 100000, burnin = 10000, thin = 45, verbose = FALSE)
  out[[length(out)+1]] <- row(paste("stratum", s), m, nrow(z), sprintf("%d papers", nlevels(z$PaperID)))
  cat("stratum", s, "done\n")
}
## (3) interval models (as model-mcmc-logt_locise.R)
z <- w[!is.na(w$Gen.interval), ]; g <- pmax(z$Gen.interval, 0.1); med <- median(z$Gen.interval)
z$L.Gen <- log2(g) - log2(med)
m <- MCMCglmm(Log.Change ~ L.Gen, random = ~PaperID, data = z, mev = z$v, prior = prior, nitt = 60000, burnin = 6000, thin = 20, verbose = FALSE)
out[[length(out)+1]] <- row("log_gen: lnRR ~ L.Gen | PaperID", m, nrow(z), sprintf("intercept at median interval %g gen; slope per doubling (raw log units)", med))
if (!all(is.na(z$M.Year.Midpoint))) {
  zz <- z[!is.na(z$M.Year.Midpoint), ]
  m <- MCMCglmm(Log.Change ~ L.Gen + M.Year.Midpoint, random = ~PaperID, data = zz, mev = zz$v, prior = prior, nitt = 60000, burnin = 6000, thin = 20, verbose = FALSE)
  out[[length(out)+1]] <- row("log_full_M: lnRR ~ L.Gen + M.Year.Midpoint | PaperID", m, nrow(zz), "slope per doubling; year slope per year (raw log units)")
}
## (4) means
out[[length(out)+1]] <- data.frame(label = "unweighted geometric mean, all rows", n = n_all, center_pct = gm_all, lo_pct=NA, hi_pct=NA, pMCMC=NA, raw_center=NA, ess=NA, slope=NA, slope_lo=NA, slope_hi=NA, slope_pMCMC=NA, year_slope=NA, year_pMCMC=NA, note="100*(exp(mean lnRR)-1)")
out[[length(out)+1]] <- data.frame(label = "unweighted geometric mean, rows with SE", n = nrow(w), center_pct = gm_w, lo_pct=NA, hi_pct=NA, pMCMC=NA, raw_center=NA, ess=NA, slope=NA, slope_lo=NA, slope_hi=NA, slope_pMCMC=NA, year_slope=NA, year_pMCMC=NA, note="")
res <- do.call(rbind, out)
write.csv(res, "tmp/b3_lnRR_strata_interval_locise.csv", row.names = FALSE)
print(res[, c("label","n","center_pct","lo_pct","hi_pct","pMCMC","slope","slope_lo","slope_hi","slope_pMCMC","year_pMCMC","note")], digits = 3)
