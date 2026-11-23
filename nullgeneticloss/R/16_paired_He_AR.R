## 16_paired_He_AR.R -- paired within-study test: He/pi change vs allelic richness (AR/A) change
## on the same study x species x location x time pair. PI question (2026-10-25): if the same studies
## that report He/pi also report allelic richness and A shows no signal, the He signal is suspect,
## because allelic richness should decay faster than heterozygosity under contraction.
## Run from nullgeneticloss/:  Rscript R/16_paired_He_AR.R
suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(MCMCglmm); library(coda) })
set.seed(20261024)
source("../functions-gendivmeta.R")   # compute_diversity_change, metaztest, metamcmc
DATA <- "../Supporting Data 3 (systematic review dataset)- Final Dataset.csv"
d <- read.csv(DATA, stringsAsFactors = FALSE)
num <- function(x) suppressWarnings(as.numeric(x))
for (v in c("Early.Sample.N","Recent.Sample.N","N.Loci","Gen.interval","Early.Diversity","Recent.Diversity",
            "Early.Error","Recent.Error","HedgesG","HedgesG.err","AR.N","ES.Early.N","ES.Recent.N","ES.Early.SD","ES.Recent.SD",
            "Early.Sampling.Year","Recent.Sampling.Year","Statistical.Method"))
  d[[v]] <- num(d[[v]])
d$HedgesG.se <- sqrt(d$HedgesG.var <- d$HedgesG.err)   # HedgesG.err is the sampling VARIANCE (DECISIONS G1)
d$row <- seq_len(nrow(d))

## ---- per-row percent change and SE (Error.Type-aware, as the supplement does) ----
cdc <- compute_diversity_change(d)   # returns a reduced data frame (same row order); take what we need
stopifnot(nrow(cdc) == nrow(d))
d$pct <- cdc$Percent.Change; d$pct_se <- cdc$SE.Percent.Change
## loci-based SE alternative: reported SD treated as across-locus SD -> SE = SD/sqrt(L) (PI point 1)
sd_e <- ifelse(d$Error.Type == "SD", d$Early.Error, ifelse(d$Error.Type == "SE", d$Early.Error*sqrt(d$Early.Sample.N), NA))
sd_r <- ifelse(d$Error.Type == "SD", d$Recent.Error, ifelse(d$Error.Type == "SE", d$Recent.Error*sqrt(d$Recent.Sample.N), NA))
L <- pmax(d$N.Loci, 1)
d$pct_se_loci <- 100 * sqrt((sd_e^2 + sd_r^2) / L) / d$Early.Diversity
d$pct_z <- d$pct / d$pct_se
d$g_z  <- d$HedgesG / d$HedgesG.se

## ---- cleaning flags as in the clean subsets (Text S1) ----
d$clean <- with(d, Statistical.Method == 2 & is.na(Domestic.Pest.Pathogen.Status) & Genome == "Nuclear" & is.na(Extreme.Value))
d$clean[is.na(d$clean)] <- FALSE

keys <- c("PaperID","Binomen.rotl","Location","Early.Sampling.Year","Recent.Sampling.Year")
he <- d[d$Diversity.Type %in% c("He","pi"), ]
ar <- d[d$Diversity.Type %in% c("AR","A"),  ]
cols <- c(keys, "row","Diversity.Type","Early.Sample.N","Recent.Sample.N","N.Loci","AR.N","Gen.interval","Marker.Type.Grouped",
          "Early.Diversity","Recent.Diversity","pct","pct_se","pct_se_loci","pct_z","HedgesG","HedgesG.se","g_z","clean","Error.Type")
pairs <- merge(he[, cols], ar[, cols], by = keys, suffixes = c("_he","_ar"))
pairs$strict <- with(pairs, Early.Sample.N_he == Early.Sample.N_ar & Recent.Sample.N_he == Recent.Sample.N_ar & N.Loci_he == N.Loci_ar)
pairs$strict[is.na(pairs$strict)] <- FALSE
## prefer AR over A for the same He row
pairs <- pairs %>% group_by(row_he) %>%
  mutate(has_AR = any(Diversity.Type_ar == "AR")) %>%
  filter(!has_AR | Diversity.Type_ar == "AR") %>% ungroup()
## one AR row per He row (if several, keep the strict one, else the first)
pairs <- pairs %>% arrange(row_he, desc(strict)) %>% group_by(row_he) %>% slice(1) %>% ungroup()
pairs$both_clean <- pairs$clean_he & pairs$clean_ar
pairs$finite <- with(pairs, is.finite(pct_he) & is.finite(pct_ar) & abs(pct_he) < 200 & abs(pct_ar) < 200)
pairs$gen_stratum <- cut(pairs$Gen.interval_he, c(-Inf, 2, 10, Inf), labels = c("<=2 gen","2-10 gen",">10 gen"))
pairs$marker <- ifelse(pairs$Marker.Type.Grouped_he == "Microsatellite", "Microsatellite", "Other")
write.csv(pairs, "tmp/paired_he_ar_pairs.csv", row.names = FALSE)

cat(sprintf("All pairs (one AR/A row per He/pi row): %d; strict %d; both-clean %d; both-clean & finite %d; strict & clean & finite %d\n",
            nrow(pairs), sum(pairs$strict), sum(pairs$both_clean), sum(pairs$both_clean & pairs$finite), sum(pairs$strict & pairs$both_clean & pairs$finite)))
cat("AR vs A among all pairs:\n"); print(table(pairs$Diversity.Type_ar))
cat("He vs pi among all pairs:\n"); print(table(pairs$Diversity.Type_he))

## does %dA depend on the sample-size ratio (raw allele counts rise with n)?
pa <- pairs[pairs$Diversity.Type_ar == "A" & pairs$finite, ]
if (nrow(pa) > 10) { ct <- cor.test(pa$pct_ar, log(pa$Recent.Sample.N_ar/pa$Early.Sample.N_ar), method = "spearman", exact = FALSE)
  cat(sprintf("A rows: Spearman rho(%%dA, log n_recent/n_early) = %.2f, P = %.3g, n = %d\n", ct$estimate, ct$p.value, nrow(pa))) }
cat(sprintf("A rows: median n_recent/n_early = %.2f; mean log ratio = %.2f; share with larger recent sample = %.2f\n",
            median(pa$Recent.Sample.N_ar/pa$Early.Sample.N_ar, na.rm=TRUE), mean(log(pa$Recent.Sample.N_ar/pa$Early.Sample.N_ar), na.rm=TRUE),
            mean(pa$Recent.Sample.N_ar > pa$Early.Sample.N_ar, na.rm=TRUE)))
pr <- pairs[pairs$Diversity.Type_ar == "AR" & pairs$finite, ]
if (nrow(pr) > 10) { ct <- cor.test(pr$pct_ar, log(pr$Recent.Sample.N_ar/pr$Early.Sample.N_ar), method = "spearman", exact = FALSE)
  cat(sprintf("AR rows: Spearman rho(%%dAR, log n_recent/n_early) = %.2f, P = %.3g, n = %d\n", ct$estimate, ct$p.value, nrow(pr))) }

## ---- analysis function on a pair set ----
analyse <- function(p, label) {
  p <- p[p$finite, ]
  n <- nrow(p)
  out <- list(set = label, n_pairs = n, n_papers = length(unique(p$PaperID)), n_species = length(unique(p$Binomen.rotl)),
              n_AR = sum(p$Diversity.Type_ar == "AR"), n_A = sum(p$Diversity.Type_ar == "A"))
  if (n < 10) return(as.data.frame(out))
  cp <- cor.test(p$pct_he, p$pct_ar); cs <- cor.test(p$pct_he, p$pct_ar, method = "spearman", exact = FALSE)
  out$r_pearson <- unname(cp$estimate); out$r_lo <- cp$conf.int[1]; out$r_hi <- cp$conf.int[2]; out$rho_spearman <- unname(cs$estimate)
  sg <- sign(p$pct_he); sa <- sign(p$pct_ar)
  out$both_down <- sum(sg < 0 & sa < 0); out$both_up <- sum(sg > 0 & sa > 0); out$discordant <- sum(sg * sa < 0)
  out$he_down_frac <- mean(sg < 0); out$ar_down_frac <- mean(sa < 0)
  out$p_he_down <- binom.test(sum(sg < 0), sum(sg != 0))$p.value; out$p_ar_down <- binom.test(sum(sa < 0), sum(sa != 0))$p.value
  dd <- p$pct_ar - p$pct_he
  tt <- t.test(dd); ww <- wilcox.test(dd, exact = FALSE)
  out$diff_mean <- mean(dd); out$diff_lo <- tt$conf.int[1]; out$diff_hi <- tt$conf.int[2]; out$diff_median <- median(dd); out$diff_wilcox_p <- ww$p.value
  out$mean_pct_he <- mean(p$pct_he); out$mean_pct_ar <- mean(p$pct_ar); out$median_pct_he <- median(p$pct_he); out$median_pct_ar <- median(p$pct_ar)
  ## within He-declining pairs: does AR decline more?
  hd <- p[p$pct_he < 0, ]
  out$n_he_down <- nrow(hd); out$frac_AR_declines_more <- mean(hd$pct_ar < hd$pct_he); out$frac_AR_also_down <- mean(hd$pct_ar < 0)
  out$median_ratio_AR_over_He_in_he_down <- median(hd$pct_ar / hd$pct_he)
  ## within He-declining-significantly pairs (per-study z with SE = sqrt(HedgesG.err), nominal 0.05 and Bonferroni over the pair set)
  sig <- p$pct_he < 0 & is.finite(p$g_z_he) & 2*pnorm(-abs(p$g_z_he)) < 0.05
  out$n_he_sig_down_nominal <- sum(sig); out$frac_AR_down_in_sig <- if (sum(sig) > 0) mean(p$pct_ar[sig] < 0) else NA
  out$mean_pct_ar_in_sig <- if (sum(sig) > 0) mean(p$pct_ar[sig]) else NA; out$mean_pct_he_in_sig <- if (sum(sig) > 0) mean(p$pct_he[sig]) else NA
  sigB <- p$pct_he < 0 & is.finite(p$g_z_he) & 2*pnorm(-abs(p$g_z_he)) < 0.05/n
  out$n_he_sig_down_bonf <- sum(sigB); out$frac_AR_down_in_bonf <- if (sum(sigB) > 0) mean(p$pct_ar[sigB] < 0) else NA
  out$mean_pct_ar_in_bonf <- if (sum(sigB) > 0) mean(p$pct_ar[sigB]) else NA; out$mean_pct_he_in_bonf <- if (sum(sigB) > 0) mean(p$pct_he[sigB]) else NA
  ## inverse-variance weighted means (SE of % change, supplement convention)
  okw <- is.finite(p$pct_se_he) & p$pct_se_he > 0 & is.finite(p$pct_se_ar) & p$pct_se_ar > 0
  if (sum(okw) > 10) {
    zh <- metaztest(p$pct_he[okw], p$pct_se_he[okw]); za <- metaztest(p$pct_ar[okw], p$pct_se_ar[okw])
    out$wt_pct_he <- zh$Weighted_mean; out$wt_pct_ar <- za$Weighted_mean; out$n_weighted <- sum(okw)
  }
  as.data.frame(out)
}

sets <- list(all_finite = pairs, both_clean = pairs[pairs$both_clean, ], strict_clean = pairs[pairs$strict & pairs$both_clean, ],
             clean_AR_only = pairs[pairs$both_clean & pairs$Diversity.Type_ar == "AR", ], clean_A_only = pairs[pairs$both_clean & pairs$Diversity.Type_ar == "A", ],
             clean_le2gen = pairs[pairs$both_clean & pairs$gen_stratum == "<=2 gen", ], clean_2to10gen = pairs[pairs$both_clean & pairs$gen_stratum == "2-10 gen", ],
             clean_gt10gen = pairs[pairs$both_clean & pairs$gen_stratum == ">10 gen", ], clean_microsat = pairs[pairs$both_clean & pairs$marker == "Microsatellite", ],
             clean_othermarker = pairs[pairs$both_clean & pairs$marker == "Other", ],
             strict_AR_only = pairs[pairs$strict & pairs$both_clean & pairs$Diversity.Type_ar == "AR", ],
             strict_A_only  = pairs[pairs$strict & pairs$both_clean & pairs$Diversity.Type_ar == "A", ],
             AR_only_le2gen = pairs[pairs$both_clean & pairs$Diversity.Type_ar == "AR" & pairs$gen_stratum == "<=2 gen", ],
             AR_only_gt2gen = pairs[pairs$both_clean & pairs$Diversity.Type_ar == "AR" & pairs$gen_stratum != "<=2 gen", ],
             AR_only_gt10gen = pairs[pairs$both_clean & pairs$Diversity.Type_ar == "AR" & pairs$gen_stratum == ">10 gen", ])
summ <- bind_rows(lapply(names(sets), function(k) analyse(sets[[k]], k)))
print(as.data.frame(summ[, c("set","n_pairs","n_papers","n_species","n_AR","n_A","r_pearson","he_down_frac","ar_down_frac","both_down","both_up","discordant",
                             "mean_pct_he","mean_pct_ar","diff_mean","diff_lo","diff_hi","n_he_down","frac_AR_declines_more","median_ratio_AR_over_He_in_he_down")]), digits = 3)

## ---- pooled MCMCglmm on exactly the paired rows (percent scale; PaperID random; weak prior; mev = SE^2) ----
fit_pct <- function(df, var, se, label) {
  x <- df[, c("PaperID", var, se)]; names(x) <- c("PaperID","y","se"); x <- x[is.finite(x$y) & is.finite(x$se) & x$se > 0, ]
  m <- MCMCglmm(y ~ 1, random = ~PaperID, data = x, mev = x$se^2, verbose = FALSE,
                prior = list(R = list(V = 1, nu = 0.002), G = list(G1 = list(V = 1, nu = 0.002))), nitt = 23000, burnin = 3000, thin = 20)
  s <- summary(m)$solutions
  data.frame(label = label, n = nrow(x), mean = s[1,1], lo = s[1,2], hi = s[1,3], pMCMC = s[1,5])
}
mc <- list()
for (k in c("both_clean","strict_clean","clean_AR_only","clean_A_only","strict_AR_only","strict_A_only","AR_only_le2gen","AR_only_gt2gen","AR_only_gt10gen","clean_le2gen","clean_gt10gen","clean_microsat")) {
  p <- sets[[k]]; p <- p[p$finite, ]
  if (nrow(p) < 30) next
  set.seed(20261024); mc[[length(mc)+1]] <- fit_pct(p, "pct_he", "pct_se_he", paste0(k, " | He/pi %"))
  set.seed(20261024); mc[[length(mc)+1]] <- fit_pct(p, "pct_ar", "pct_se_ar", paste0(k, " | AR/A %"))
  if (k == "both_clean") {  # loci-based SE sensitivity (PI point 1)
    set.seed(20261024); mc[[length(mc)+1]] <- fit_pct(p, "pct_he", "pct_se_loci_he", paste0(k, " | He/pi % (SE = SD/sqrt(L))"))
    set.seed(20261024); mc[[length(mc)+1]] <- fit_pct(p, "pct_ar", "pct_se_loci_ar", paste0(k, " | AR/A % (SE = SD/sqrt(L))"))
  }
}
mcd <- bind_rows(mc); print(mcd, digits = 3)
## Hedges g (Shaw's column, per-locus n) on the paired clean rows
fit_g <- function(df, label) { x <- df[is.finite(df$HedgesG_he) & is.finite(df$HedgesG.se_he) & is.finite(df$HedgesG_ar) & is.finite(df$HedgesG.se_ar), ]
  set.seed(20261024); a <- MCMCglmm(HedgesG_he ~ 1, random = ~PaperID, data = x, mev = x$HedgesG.se_he^2, verbose = FALSE,
                  prior = list(R = list(V = 1, nu = 0.002), G = list(G1 = list(V = 1, nu = 0.002))), nitt = 23000, burnin = 3000, thin = 20)
  set.seed(20261024); b <- MCMCglmm(HedgesG_ar ~ 1, random = ~PaperID, data = x, mev = x$HedgesG.se_ar^2, verbose = FALSE,
                  prior = list(R = list(V = 1, nu = 0.002), G = list(G1 = list(V = 1, nu = 0.002))), nitt = 23000, burnin = 3000, thin = 20)
  sa <- summary(a)$solutions; sb <- summary(b)$solutions
  rbind(data.frame(label = paste0(label, " | He/pi g"), n = nrow(x), mean = sa[1,1], lo = sa[1,2], hi = sa[1,3], pMCMC = sa[1,5]),
        data.frame(label = paste0(label, " | AR/A g"), n = nrow(x), mean = sb[1,1], lo = sb[1,2], hi = sb[1,3], pMCMC = sb[1,5])) }
pg <- sets$both_clean; pg <- pg[pg$finite, ]
gd <- fit_g(pg, "both_clean"); pgA <- sets$clean_AR_only; pgA <- pgA[pgA$finite, ]; gd <- rbind(gd, fit_g(pgA, "clean_AR_only")); print(gd, digits = 3)
mcd <- bind_rows(mcd, gd)
write.csv(summ, "tmp/paired_he_ar_summary.csv", row.names = FALSE)
write.csv(mcd, "tmp/paired_he_ar_mcmc.csv", row.names = FALSE)

## ---- theoretical expectation: WF contraction simulation ratio |dM|/|dHe| ----
cs <- read.csv("../tmp/popgen_null/contraction_simulation.csv")
cs2 <- cs[cs$t %in% c(2, 5, 10) & cs$pct_Ne_reduction %in% c(10, 20, 50, 75, 90), c("N0","N1","t","pct_Ne_reduction","mean_He_pct","mean_M_pct")]
cat("WF contraction simulation (N0=10,000), He vs M percent change by t and Ne reduction:\n"); print(cs2, digits = 3)

## ---- figure ----
pf <- sets$clean_AR_only; pf <- pf[pf$finite, ]   # figure on rarefied-AR pairs (A is confounded by sample size)
g1 <- ggplot(pf, aes(x = pct_he, y = pct_ar, colour = ifelse(strict, "same samples and loci", "same study, different n or loci"))) +
  geom_abline(slope = 1, intercept = 0, colour = "grey50") + geom_hline(yintercept = 0, colour = "grey80") + geom_vline(xintercept = 0, colour = "grey80") +
  geom_point(alpha = 0.6, size = 1.6) + coord_cartesian(xlim = c(-60, 60), ylim = c(-60, 60)) +
  scale_colour_manual("", values = c("navy", "orange")) +
  labs(x = "Heterozygosity change (%)", y = "Allelic richness change (%)") + theme_minimal(base_family = "serif") + theme(legend.position = "bottom")
dd <- pf$pct_ar - pf$pct_he
g2 <- ggplot(data.frame(dd = dd[abs(dd) < 60]), aes(x = dd)) + geom_histogram(bins = 60, fill = "grey60") + geom_vline(xintercept = 0) +
  geom_vline(xintercept = mean(dd), colour = "red") + labs(x = "Allelic richness change minus heterozygosity change (percentage points)", y = "Pairs") +
  theme_minimal(base_family = "serif")
suppressWarnings({ library(cowplot); pg2 <- plot_grid(g1, g2, ncol = 2, labels = c("a","b"), rel_widths = c(1.1, 1)) })
ggsave("figs/paired_he_ar.pdf", pg2, width = 10, height = 5); ggsave("figs/paired_he_ar.png", pg2, width = 10, height = 5, dpi = 200)
cat("Done.\n")
