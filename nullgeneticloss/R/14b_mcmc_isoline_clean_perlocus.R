## 14b_mcmc_isoline_clean_perlocus.R  (A4, 2026-10-24)
## Copy of 14_mcmc_isoline_clean.R, Hedges' g part ONLY (the % iso-lines do not depend on n and are not rerun).
## Change vs 14_: g and its sampling variance use Shaw's PER-LOCUS sample sizes (ES.Early.N/ES.Recent.N;
## fallback N.Loci), and every mev is a VARIANCE (synthetic: computed variance; observed: HedgesG.err as is,
## not squared). DECISIONS.md G1/G2. Iso-lines for g = -0.05 and g = -0.058 (and the refitted observed
## same-row value) per Ne, interpolated linearly in decline % and in log(N0/N1).
## Writes NEW files only: tmp/mcmc_isoline_clean_v3_g.csv, tmp/mcmc_isoline_clean_v3_g_perfit.csv,
## tmp/mcmc_isoline_clean_v3_g_summary.csv.  Run from nullgeneticloss/ root.
suppressPackageStartupMessages({ library(dplyr); library(MCMCglmm); library(parallel) })
t0 <- Sys.time()
NGL <- "."; DATA <- file.path("..", "Supporting Data 3 (systematic review dataset)- Final Dataset.csv")
NREP <- as.integer(Sys.getenv("NREP", "15")); NCORE <- min(8, detectCores()); NITT <- 23000; BURN <- 3000; THIN <- 20
REF_G <- c(-0.05, -0.058)

d <- read.csv(DATA, check.names = TRUE, stringsAsFactors = FALSE)
num <- function(x) suppressWarnings(as.numeric(x))
for (col in c("Early.Sample.N","Recent.Sample.N","Early.Diversity","Recent.Diversity","ES.Early.SD","ES.Recent.SD","ES.Early.N","ES.Recent.N","N.Loci")) d[[col]] <- num(d[[col]])
d <- d %>% mutate(fb_n = !(is.finite(ES.Early.N) & ES.Early.N > 0 & is.finite(ES.Recent.N) & ES.Recent.N > 0),
                  n1_pl = ifelse(fb_n, N.Loci, ES.Early.N), n2_pl = ifelse(fb_n, N.Loci, ES.Recent.N))
imp <- d %>% filter(Diversity.Type.Group %in% c("Group1","Group2","Group3"), Early.Diversity > 0, Recent.Diversity > 0) %>%
  group_by(Diversity.Type.Group) %>% summarise(med_e = median(ES.Early.SD[ES.Early.SD > 0], na.rm=TRUE), med_r = median(ES.Recent.SD[ES.Recent.SD > 0], na.rm=TRUE), .groups="drop")
d <- d %>% left_join(imp, by="Diversity.Type.Group") %>%
  mutate(SD_early = ifelse(is.na(ES.Early.SD) | ES.Early.SD <= 0, med_e, ES.Early.SD), SD_recent = ifelse(is.na(ES.Recent.SD) | ES.Recent.SD <= 0, med_r, ES.Recent.SD))

ci <- read.csv(file.path("..", "tmp", "dfpici.csv"), stringsAsFactors = FALSE)
x <- d[ci$observation, ]
stopifnot(all(x$PaperID == ci$PaperID), all(x$Binomen.rotl == ci$Binomen.rotl), all(abs(x$Early.Diversity - ci$Early.Diversity) < 1e-9))
ci$RowID <- x$RowID; ci$SD_early <- x$SD_early; ci$SD_recent <- x$SD_recent; ci$n1_pl <- x$n1_pl; ci$n2_pl <- x$n2_pl; ci$fb_n <- x$fb_n
ci$Recent.Diversity.shaw <- x$Recent.Diversity
cat(sprintf("Clean rows: %d; per-locus n fallback to N.Loci: %d\n", nrow(ci), sum(ci$fb_n)))

compute_hedges <- function(M1, M2, SD1, SD2, N1, N2) { pooled <- pmax(sqrt(((N1-1)*SD1^2 + (N2-1)*SD2^2)/(N1+N2-2)), 1e-9)
  g <- (1 - 3/(4*(N1+N2) - 9)) * (M2 - M1)/pooled; list(g = g, var = (N1+N2)/(N1*N2) + g^2/(2*(N1+N2-2))) }
prior <- list(R = list(V = 1, nu = 0.002), G = list(G1 = list(V = 1, nu = 0.002)))
fit_int <- function(y, v, paper, seed) { set.seed(seed)
  df <- data.frame(y = y, v = v, PaperID = factor(paper)); df <- df[is.finite(df$y) & is.finite(df$v) & df$v > 0, ]
  m <- MCMCglmm(y ~ 1, random = ~PaperID, mev = df$v, data = df, prior = prior, nitt = NITT, burnin = BURN, thin = THIN, verbose = FALSE)
  s <- m$Sol[, "(Intercept)"]; hp <- coda::HPDinterval(s)
  c(mean = mean(s), lo = unname(hp[1]), hi = unname(hp[2]), pMCMC = 2*min(mean(s > 0), mean(s < 0)), n = nrow(df)) }

sim_files <- list.files(file.path(NGL,"tmp"), pattern = "^micro_sweep_Ne.*\\.csv$", full.names = TRUE)
sim <- do.call(rbind, lapply(sim_files, function(f) { s <- read.csv(f, stringsAsFactors = FALSE)
  s[s$change_c <= 0 & s$rep < NREP, c("RowID","Ne_anc","change_c","rep","He_early_sim","He_recent_sim")] }))
meta <- ci %>% select(RowID, PaperID, Early.Diversity, n1_pl, n2_pl, SD_early, SD_recent)
m <- sim %>% filter(is.finite(He_early_sim), is.finite(He_recent_sim), He_early_sim > 1e-9) %>% inner_join(meta, by = "RowID") %>%
  mutate(sim_delta = (He_recent_sim - He_early_sim)/He_early_sim, synth_recent = Early.Diversity*(1 + sim_delta))
es <- compute_hedges(m$Early.Diversity, m$synth_recent, m$SD_early, m$SD_recent, m$n1_pl, m$n2_pl)
m$g <- es$g; m$varg <- es$var
cat(sprintf("Clean rows in sweep: %d of %d\n", n_distinct(m$RowID), nrow(ci)))

## observed references (mev = HedgesG.err, a variance): Shaw columns on 916 and 901; per-locus recomputed g on 901
o901 <- ci[ci$RowID %in% unique(m$RowID), ]
eo <- compute_hedges(o901$Early.Diversity, o901$Recent.Diversity.shaw, o901$SD_early, o901$SD_recent, o901$n1_pl, o901$n2_pl)
obs <- rbind(
  data.frame(set = "916_ShawColumns_mevErr", t(fit_int(ci$HedgesG, ci$HedgesG.err, ci$PaperID, 2))),
  data.frame(set = "901_ShawColumns_mevErr", t(fit_int(o901$HedgesG, o901$HedgesG.err, o901$PaperID, 4))),
  data.frame(set = "901_recomputed_perlocus", t(fit_int(eo$g, eo$var, o901$PaperID, 5))),
  data.frame(set = "916_ShawColumns_mevErr2_OLD", t(fit_int(ci$HedgesG, ci$HedgesG.err^2, ci$PaperID, 2))))
cat("\nObserved MCMCglmm g:\n"); print(obs, digits = 3)
G_OBS <- obs$mean[obs$set == "901_ShawColumns_mevErr"]

cells <- m %>% distinct(Ne_anc, change_c, rep) %>% arrange(Ne_anc, desc(change_c), rep)
cat(sprintf("\nFitting %d synthetic datasets (g only) on %d cores\n", nrow(cells), NCORE))
res <- mclapply(seq_len(nrow(cells)), function(i) { z <- m[m$Ne_anc == cells$Ne_anc[i] & m$change_c == cells$change_c[i] & m$rep == cells$rep[i], ]
  fg <- fit_int(z$g, z$varg, z$PaperID, 20000 + i)
  data.frame(Ne_anc = cells$Ne_anc[i], change_c = cells$change_c[i], rep = cells$rep[i], N = fg["n"],
             g_mcmc = fg["mean"], g_mcmc_lo = fg["lo"], g_mcmc_hi = fg["hi"], g_mcmc_p = fg["pMCMC"]) }, mc.cores = NCORE, mc.preschedule = FALSE)
bad <- vapply(res, function(r) !is.data.frame(r), logical(1)); if (any(bad)) { cat("Failed fits:", sum(bad), "\n"); print(res[bad][1]) }
res <- do.call(rbind, res[!bad]); rownames(res) <- NULL
write.csv(res, file.path(NGL, "tmp/mcmc_isoline_clean_v3_g_perfit.csv"), row.names = FALSE)

summ <- res %>% group_by(Ne_anc, change_c) %>%
  summarise(n_fits = n(), N_rows = median(N), g_intercept_mean = mean(g_mcmc), g_p025 = quantile(g_mcmc, .025), g_p975 = quantile(g_mcmc, .975),
            g_lo = min(g_mcmc), g_hi = max(g_mcmc), frac_g_sig = mean(g_mcmc_p < 0.05), .groups = "drop") %>%
  arrange(Ne_anc, desc(change_c)) %>% mutate(decline_pct = -100*change_c)
write.csv(summ, file.path(NGL, "tmp/mcmc_isoline_clean_v3_g.csv"), row.names = FALSE)
cat("\nPer cell:\n"); print(as.data.frame(summ), digits = 3)

iso <- function(x, y, ref) { o <- order(x); x <- x[o]; y <- y[o]
  if (y[1] <= ref) return(x[1]); i <- which(y <= ref)[1]; if (is.na(i)) return(NA_real_)
  x[i-1] + (ref - y[i-1])*(x[i] - x[i-1])/(y[i] - y[i-1]) }
iso_log <- function(dec, y, ref) { L <- iso(-log(1 - dec/100), y, ref); 100*(1 - exp(-L)) }
REFS <- c(g_m0.050 = REF_G[1], g_m0.058 = REF_G[2], g_obs901_ShawColumns_mevErr = G_OBS)
iso_tab <- do.call(rbind, lapply(sort(unique(summ$Ne_anc)), function(ne) { s <- summ[summ$Ne_anc == ne, ]
  do.call(rbind, lapply(names(REFS), function(r) { a <- iso(s$decline_pct, s$g_intercept_mean, REFS[r]); b <- iso_log(s$decline_pct, s$g_intercept_mean, REFS[r])
    data.frame(Ne_anc = ne, reference = r, ref_value = unname(REFS[r]), decline_linear = a, decline_logN = b,
               statement = if (is.na(a)) "> 99% (not reached)" else if (a > 90 & a < 99) sprintf(">= %.0f%%", floor(min(a, b))) else sprintf("%.0f%% (log-N %.0f%%)", a, b),
               g_at_max_decline = s$g_intercept_mean[which.max(s$decline_pct)]) })) }))
write.csv(iso_tab, file.path(NGL, "tmp/mcmc_isoline_clean_v3_g_summary.csv"), row.names = FALSE)
st <- summ %>% filter(change_c == 0) %>% select(Ne_anc, st_lo = g_p025, st_hi = g_p975)
dist <- summ %>% filter(change_c < 0) %>% left_join(st, by = "Ne_anc") %>% mutate(overlaps_stable = g_p975 >= st_lo & g_p025 <= st_hi)
cat("\nDistinguishability (MCMC g, 95% over fits vs stable):\n"); print(as.data.frame(dist[, c("Ne_anc","decline_pct","g_intercept_mean","g_p025","g_p975","st_lo","st_hi","overlaps_stable")]), digits = 3)
cat("\nIso-lines (true uniform decline %):\n"); print(iso_tab, digits = 3)
cat(sprintf("\nRuntime: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
