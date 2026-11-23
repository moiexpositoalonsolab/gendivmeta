## 21_b8_metric_checks.R -- B8 premise audit of metric-comparison claims (paired He vs AR; raw A; per-metric table).
## Run from nullgeneticloss/:  Rscript R/21_b8_metric_checks.R   (outputs tmp/b8_*.csv)
suppressPackageStartupMessages({ library(dplyr); library(MCMCglmm) })
set.seed(20261024)
source("../functions-gendivmeta.R")
num <- function(x) suppressWarnings(as.numeric(x))
p <- read.csv("tmp/paired_he_ar_pairs.csv", stringsAsFactors = FALSE)
d <- read.csv("../Supporting Data 3 (systematic review dataset)- Final Dataset.csv", stringsAsFactors = FALSE)
for (v in c("Early.Sample.N","Recent.Sample.N","N.Loci","Gen.interval","Early.Diversity","Recent.Diversity","Early.Error","Recent.Error",
            "HedgesG","HedgesG.err","AR.N","Early.Sampling.Year","Recent.Sampling.Year","Statistical.Method")) d[[v]] <- num(d[[v]])
d$HedgesG.se <- sqrt(d$HedgesG.err); d$row <- seq_len(nrow(d))
cdc <- compute_diversity_change(d); d$pct <- cdc$Percent.Change; d$pct_se <- cdc$SE.Percent.Change
d$clean <- with(d, Statistical.Method == 2 & is.na(Domestic.Pest.Pathogen.Status) & Genome == "Nuclear" & is.na(Extreme.Value)); d$clean[is.na(d$clean)] <- FALSE

fit <- function(x, y, se, label, extra_random = NULL) {
  x <- x[is.finite(x[[y]]) & is.finite(x[[se]]) & x[[se]] > 0, ]
  if (nrow(x) < 30) return(data.frame(label = label, n = nrow(x), mean = NA, lo = NA, hi = NA, pMCMC = NA))
  rf <- if (is.null(extra_random)) ~PaperID else as.formula(paste("~PaperID +", extra_random))
  G <- if (is.null(extra_random)) list(G1 = list(V = 1, nu = 0.002)) else list(G1 = list(V = 1, nu = 0.002), G2 = list(V = 1, nu = 0.002))
  x$y <- x[[y]]; x$mev <- x[[se]]^2
  set.seed(20261024)
  m <- MCMCglmm(y ~ 1, random = rf, data = x, mev = x$mev, verbose = FALSE, prior = list(R = list(V = 1, nu = 0.002), G = G),
                nitt = 23000, burnin = 3000, thin = 20)
  s <- summary(m)$solutions
  data.frame(label = label, n = nrow(x), mean = s[1,1], lo = s[1,2], hi = s[1,3], pMCMC = s[1,5])
}
pairfits <- function(x, label, extra_random = NULL) rbind(fit(x, "pct_he", "pct_se_he", paste(label, "| He/pi %"), extra_random),
                                                           fit(x, "pct_ar", "pct_se_ar", paste(label, "| AR %"), extra_random))
res <- list()
cl <- p[p$both_clean & p$finite & p$Diversity.Type_ar == "AR", ]
cat("Clean AR-only pairs:", nrow(cl), "papers", length(unique(cl$PaperID)), "\n")

## 1. Alternative pairings ---------------------------------------------------------------
## 1a. species random effect added (pseudo-replication across populations of a species)
res[[1]] <- pairfits(cl, "AR-only clean + species RE", "Binomen.rotl")
## 1b. exclude papers that report BOTH A and AR anywhere (selection by metric reporting)
both_metric_papers <- unique(d$PaperID[d$Diversity.Type == "A"]) ; both_metric_papers <- intersect(both_metric_papers, unique(d$PaperID[d$Diversity.Type == "AR"]))
res[[2]] <- pairfits(cl[!cl$PaperID %in% both_metric_papers, ], "AR-only clean, papers without any A rows")
## 1c. microsatellites only; allozymes excluded
res[[3]] <- pairfits(cl[cl$Marker.Type.Grouped_he == "Microsatellite", ], "AR-only clean, microsatellites")
res[[4]] <- pairfits(cl[cl$Marker.Type.Grouped_he != "Allozyme", ], "AR-only clean, no allozymes")
## 1d. pairing on identical samples ignoring Location (PaperID + species + n_early + n_recent + N.Loci + years)
he <- d[d$Diversity.Type %in% c("He","pi") & d$clean, ]; ar <- d[d$Diversity.Type == "AR" & d$clean, ]
k2 <- c("PaperID","Binomen.rotl","Early.Sample.N","Recent.Sample.N","N.Loci","Early.Sampling.Year","Recent.Sampling.Year")
alt <- merge(he[, c(k2, "row","pct","pct_se","HedgesG","HedgesG.se","Gen.interval","AR.N","Marker.Type.Grouped")],
             ar[, c(k2, "row","pct","pct_se","HedgesG","HedgesG.se","AR.N")], by = k2, suffixes = c("_he","_ar")) %>%
  arrange(row_he) %>% group_by(row_he) %>% slice(1) %>% ungroup()
alt <- alt[is.finite(alt$pct_he) & is.finite(alt$pct_ar) & abs(alt$pct_he) < 200 & abs(alt$pct_ar) < 200, ]
cat("Alt pairing (identical n, loci, years; Location ignored): pairs", nrow(alt), "papers", length(unique(alt$PaperID)), "\n")
res[[5]] <- pairfits(alt, "AR-only clean, identical-sample keys (no Location)")
## 1e. 2-10 generation stratum (missing from Q2's MCMC table) and the three strata
for (s in c("<=2 gen","2-10 gen",">10 gen")) res[[length(res)+1]] <- pairfits(cl[cl$gen_stratum == s, ], paste0("AR-only clean, ", s))
## 1f. one row per paper (paper means, weighted by 1/SE^2 within paper) -> simple paired t on paper means
pm <- cl %>% filter(is.finite(pct_se_he), is.finite(pct_se_ar), pct_se_he > 0, pct_se_ar > 0) %>% group_by(PaperID) %>%
  summarise(he = weighted.mean(pct_he, 1/pct_se_he^2), ar = weighted.mean(pct_ar, 1/pct_se_ar^2), n = n(), .groups = "drop")
tt <- t.test(pm$ar - pm$he); ww <- wilcox.test(pm$ar - pm$he, exact = FALSE)
paperlevel <- data.frame(n_papers = nrow(pm), mean_he = mean(pm$he), mean_ar = mean(pm$ar), diff = mean(pm$ar - pm$he), lo = tt$conf.int[1], hi = tt$conf.int[2], wilcox_p = ww$p.value,
                         frac_ar_more_negative = mean(pm$ar < pm$he))
print(paperlevel, digits = 3)

## 2. Rarefaction / sample-size artefacts ---------------------------------------------
cl$n_ratio <- log(cl$Recent.Sample.N_ar / cl$Early.Sample.N_ar)
cl$arn_over_min <- cl$AR.N_ar / pmin(cl$Early.Sample.N_ar, cl$Recent.Sample.N_ar)
ct1 <- cor.test(cl$pct_ar, cl$n_ratio, method = "spearman", exact = FALSE)
ct2 <- cor.test(cl$pct_ar - cl$pct_he, cl$n_ratio, method = "spearman", exact = FALSE)
ct3 <- cor.test(cl$pct_ar, abs(cl$n_ratio), method = "spearman", exact = FALSE)
cat(sprintf("AR-only: rho(%%dAR, log n_rec/n_early) = %.2f (P=%.3g); rho(gap, log ratio) = %.2f (P=%.3g); rho(%%dAR, |log ratio|) = %.2f (P=%.3g)\n",
            ct1$estimate, ct1$p.value, ct2$estimate, ct2$p.value, ct3$estimate, ct3$p.value))
cat("AR.N relative to min sample size: quantiles", paste(round(quantile(cl$arn_over_min, c(.05,.25,.5,.75,.95), na.rm = TRUE), 2), collapse = " "), "; share AR.N > min n:", round(mean(cl$arn_over_min > 1, na.rm = TRUE), 3), "\n")
## pairs with equal sample sizes at both times (rarefaction ratio irrelevant)
res[[length(res)+1]] <- pairfits(cl[cl$Early.Sample.N_ar == cl$Recent.Sample.N_ar, ], "AR-only clean, equal sample sizes both times")
res[[length(res)+1]] <- pairfits(cl[cl$Early.Sample.N_ar != cl$Recent.Sample.N_ar, ], "AR-only clean, unequal sample sizes")
## 3. Historical-sample artefacts: early sampling year strata; allelic dropout would bias toward apparent INCREASES in AR/He
for (lab in c("early < 1990", "early >= 1990")) {
  sel <- if (lab == "early < 1990") cl$Early.Sampling.Year < 1990 else cl$Early.Sampling.Year >= 1990
  res[[length(res)+1]] <- pairfits(cl[sel %in% TRUE, ], paste0("AR-only clean, ", lab))
}
ct4 <- cor.test(cl$pct_ar - cl$pct_he, cl$Early.Sampling.Year, method = "spearman", exact = FALSE)
cat(sprintf("rho(AR-He gap, early sampling year) = %.2f (P=%.3g)\n", ct4$estimate, ct4$p.value))

## 4. Per-metric weighted g: dominance of a few precise rows (Ne, A, AR, He) -------------------
dom <- d %>% filter(is.finite(HedgesG), is.finite(HedgesG.err), HedgesG.err > 0, Diversity.Type %in% c("Ne","A","AR","He","pi","Ho")) %>%
  group_by(Diversity.Type) %>% mutate(w = 1/HedgesG.err) %>%
  summarise(n = n(), wt_g = sum(w*HedgesG)/sum(w), wt_se = sqrt(1/sum(w)), top5_weight_share = sum(sort(w, decreasing = TRUE)[1:min(5,n())])/sum(w),
            top1_weight_share = max(w)/sum(w), median_var = median(HedgesG.err), min_var = min(HedgesG.err), .groups = "drop")
print(as.data.frame(dom), digits = 3)
## random-effects (MCMCglmm) estimate per metric with mev = variance
pmr <- list()
for (mt in c("Ne","A","AR","He","pi","Ho")) { x <- d[d$Diversity.Type == mt, ]; x$g <- x$HedgesG; pmr[[mt]] <- fit(x, "g", "HedgesG.se", paste0("per-metric RE g | ", mt)) }
pmr <- bind_rows(pmr); print(pmr, digits = 3)

## 5. Theoretical sensitivity ratio at the data's typical interval (17_ output) ------------------
atd <- tryCatch(read.csv("tmp/allele_time_dependence.csv"), error = function(e) NULL)
if (!is.null(atd)) { cat("allele_time_dependence columns:", paste(names(atd), collapse = ", "), "\n")
  tcol <- intersect(c("t","gen","generation"), names(atd))[1]
  sub <- atd[atd[[tcol]] %in% c(1,2,5,10,50), ]; print(head(sub, 40), digits = 3) }

out <- bind_rows(res); print(out, digits = 3)
write.csv(out, "tmp/b8_alt_pairings_mcmc.csv", row.names = FALSE)
write.csv(paperlevel, "tmp/b8_paper_level.csv", row.names = FALSE)
write.csv(dom, "tmp/b8_per_metric_weight_dominance.csv", row.names = FALSE)
write.csv(pmr, "tmp/b8_per_metric_RE_g.csv", row.names = FALSE)
cat("Done.\n")
