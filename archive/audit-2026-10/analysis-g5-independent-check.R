## G5 (GRAPH-PROMPT-3, 2026-10-25): independent re-derivation of the headline numbers from Shaw et al.'s
## Supporting Data 3, written without reading the project's analysis scripts. Column semantics used:
## Statistical.Method 2 = two-time-point design (1 = coalescent, 3 = linear trend); Genome; Domestic.Pest.Pathogen.Status;
## Extreme.Value flag; Error.Type; ES.Early.SD/ES.Recent.SD = across-locus SDs; ES.Early.N/ES.Recent.N = per-locus n used for g;
## HedgesG.err = sampling VARIANCE of g; Gen.interval in generations.
suppressPackageStartupMessages({library(MCMCglmm)})
set.seed(20261025)
d <- read.csv("Supporting Data 3 (systematic review dataset)- Final Dataset.csv", check.names = TRUE, stringsAsFactors = FALSE)
names(d)[1] <- "PaperID"
d$obs <- seq_len(nrow(d))
base <- d$Statistical.Method == 2 & d$Genome == "Nuclear" & is.na(d$Domestic.Pest.Pathogen.Status) & is.na(d$Extreme.Value)
he <- base & d$Diversity.Type %in% c("He", "pi") & (d$Diversity.Type == "pi" | d$Error.Type %in% c("SD", "SE"))
ar <- base & d$Diversity.Type %in% c("AR", "A")
pct <- function(x) 100 * (x$Recent.Diversity - x$Early.Diversity) / x$Early.Diversity
se_loci <- function(x) { se_e <- x$ES.Early.SD / sqrt(x$ES.Early.N); se_r <- x$ES.Recent.SD / sqrt(x$ES.Recent.N); 100 * sqrt(se_e^2 + se_r^2) / x$Early.Diversity }
out <- list()
for (nm in c("he", "ar")) {
  x <- d[get(nm), ]; x$pct <- pct(x); x$se <- se_loci(x)
  out[[nm]] <- x
  cat(sprintf("%s: rows %d, papers %d, species %d, finite pct %d, finite SE %d, median SE %.2f\n", toupper(nm), nrow(x), length(unique(x$PaperID)), length(unique(x$Binomen.rotl)), sum(is.finite(x$pct)), sum(is.finite(x$se)), median(x$se, na.rm = TRUE)))
}
h <- out$he; h <- h[is.finite(h$pct), ]
cat(sprintf("He/pi: arithmetic %.2f, trimmed10 %.2f, median %.2f\n", mean(h$pct), mean(h$pct, trim = 0.1), median(h$pct)))
nz <- h[h$pct != 0, ]
cat(sprintf("share negative: %.1f%% of %d non-zero\n", 100 * mean(nz$pct < 0), nrow(nz)))
strat <- cut(nz$Gen.interval, c(-Inf, 1, 5, 10, Inf), labels = c("<=1", "1-5", "5-10", ">10"))
print(round(100 * tapply(nz$pct < 0, strat, mean), 1)); print(table(strat))
## m2 MCMCglmm (percentage change, PaperID random effect, weak prior, mev = SE^2)
hm <- h[is.finite(h$se) & h$se > 0, ]
prior <- list(R = list(V = 1, nu = 0.002), G = list(G1 = list(V = 1, nu = 0.002)))
m2 <- MCMCglmm(pct ~ 1, random = ~PaperID, mev = hm$se^2, data = hm, prior = prior, nitt = 20000, burnin = 3000, thin = 10, verbose = FALSE)
s <- summary(m2)$solutions; cat(sprintf("m2 (n = %d): %.2f [%.2f, %.2f], pMCMC %.3f\n", nrow(hm), s[1, 1], s[1, 2], s[1, 3], s[1, 5]))
## per-study test on Shaw's g: z = g / sqrt(HedgesG.err), two-sided normal, Bonferroni over the He/pi rows
g <- out$he; z <- g$HedgesG / sqrt(g$HedgesG.err); p <- 2 * pnorm(-abs(z)); sig <- p < 0.05 / nrow(g)
cat(sprintf("Bonferroni on g: %d significant of %d: %d declines, %d increases\n", sum(sig, na.rm = TRUE), nrow(g), sum(sig & g$HedgesG < 0, na.rm = TRUE), sum(sig & g$HedgesG > 0, na.rm = TRUE)))
## kakapo
k <- out$he[grepl("Strigops", out$he$Binomen.rotl), ]
cat(sprintf("kakapo: pct %.1f, SE %.2f, z(loci) %.2f, z(g) %.2f, Gen.interval %.2f\n", k$pct, k$se, k$pct / k$se, k$HedgesG / sqrt(k$HedgesG.err), k$Gen.interval))
## drift inversion for the significant declines
dec <- g[which(sig & g$HedgesG < 0), ]; dec$pct <- pct(dec); X <- -dec$pct / 100; t <- dec$Gen.interval
N1 <- 1 / (2 * (1 - (1 - X)^(1 / t)))
cat(sprintf("N1 for %d significant declines: median %.1f, range %.2f-%.1f; below first-sample n: %d\n", length(N1), median(N1), min(N1), max(N1), sum(N1 < dec$Early.Sample.N, na.rm = TRUE)))
print(data.frame(species = dec$Binomen.rotl, pct = round(dec$pct, 1), t = round(t, 2), N1 = round(N1, 1), n_early = dec$Early.Sample.N)[order(N1), ])
## paired He vs rarefied AR on identical samples
key <- function(x) paste(x$PaperID, x$Binomen.rotl, x$Location, x$Early.Sampling.Year, x$Recent.Sampling.Year, sep = "|")
hh <- out$he; hh$key <- key(hh); aa <- out$ar[out$ar$Diversity.Type == "AR", ]; aa$key <- key(aa)
hh <- hh[is.finite(hh$pct), ]; aa <- aa[is.finite(aa$pct), ]
pr <- merge(aggregate(pct ~ key, hh, mean), aggregate(pct ~ key, aa, mean), by = "key", suffixes = c("_He", "_AR"))
cat(sprintf("paired samples: %d; mean He %.2f, mean AR %.2f; median He %.2f, AR %.2f; mean diff (AR-He) %.2f; share AR<He %.2f\n", nrow(pr), mean(pr$pct_He), mean(pr$pct_AR), median(pr$pct_He), median(pr$pct_AR), mean(pr$pct_AR - pr$pct_He), mean(pr$pct_AR < pr$pct_He)))
## ---- part 2: follow-ups on the three discrepancies of the first run ----
cat(sprintf("trimmed means: trim 0.05 %.2f | trim 0.10 %.2f | excluding |pct| > 200 %.2f | winsorised at +/-100 %.2f\n", mean(h$pct, trim = 0.05), mean(h$pct, trim = 0.10), mean(h$pct[abs(h$pct) <= 200]), mean(pmax(pmin(h$pct, 100), -100))))
num1 <- function(v) as.numeric(sub("^([0-9.]+).*$", "\\1", as.character(v)))   # Early.Sample.N can read "51/45"
n_early <- num1(dec$Early.Sample.N)
cat(sprintf("N1 below first-sample n (numeric parse): %d of %d; below a tenth of it: %d\n", sum(N1 < n_early, na.rm = TRUE), length(N1), sum(N1 < n_early / 10, na.rm = TRUE)))
for (sd in c(1, 2)) { set.seed(sd); m <- MCMCglmm(pct ~ 1, random = ~PaperID, mev = hm$se^2, data = hm, prior = prior, nitt = 80000, burnin = 10000, thin = 50, verbose = FALSE); s <- summary(m)$solutions; cat(sprintf("m2 nitt 80k seed %d: %.2f [%.2f, %.2f], pMCMC %.3f, ESS %.0f\n", sd, s[1, 1], s[1, 2], s[1, 3], s[1, 5], s[1, 4])) }
