## 14_mcmc_isoline_clean_locise.R (E0, 2026-10-25): copy of 14_ with the loci-based per-row SE (../tmp/dfpici_locise.csv), _locise outputs, NCORE from env (default 4). g-scale sweep fits disabled (old mev convention; not part of E0) -> g columns NA.
## 14_mcmc_isoline_clean.R  (I5, 2026-10-24)
## Row- and estimator-matched iso-line for the Text S2 MCMCglmm estimate on the clean pi/He
## subset (Table S5 m2_pweak: Percent.Change ~ 1, random = ~PaperID, mev = SE.Percent.Change^2,
## prior R/G V = 1, nu = 0.002) = -1.40%, and for the Shaw-model g on pi/He (-0.05).
## For each sweep cell (Ne_anc x change_c <= 0) and all 15 reps, the 901 clean rows that were
## simulated (dfpici rows mapped to Shaw RowID via `observation` = row index) get a synthetic
## Recent = Early x (1 + sim_delta), sim_delta = (He_recent_sim - He_early_sim)/He_early_sim.
##   % outcome: Percent.Change = 100 * sim_delta, SE = the row's observed SE.Percent.Change from
##              dfpici (SE.Diff/Early*100; unchanged because Early and the SEs are fixed);
##   g outcome: Hedges' g from ES.Early.SD/ES.Recent.SD (as 13_; reproduces Shaw's HedgesG),
##              sampling variance (N1+N2)/(N1N2) + g^2/(2(N1+N2-2)).
## Each synthetic dataset is fitted with the same Shaw-style MCMCglmm (nitt 23000/3000/20).
## Writes NEW files only: tmp/mcmc_isoline_clean_v2_locise.csv, tmp/mcmc_isoline_clean_v2_perfit_locise.csv,
## tmp/mcmc_isoline_clean_v2_summary_locise.csv.  Run from nullgeneticloss/ root.
suppressPackageStartupMessages({ library(dplyr); library(MCMCglmm); library(parallel) })
t0 <- Sys.time()
NGL <- "."; DATA <- file.path("..", "Supporting Data 3 (systematic review dataset)- Final Dataset.csv")
NREP <- 15; NCORE <- as.integer(Sys.getenv("NCORE", "4")); NITT <- 23000; BURN <- 3000; THIN <- 20   # all 15 sweep reps: fits take ~3 s
REF_PCT <- -1.40; REF_G <- c(-0.05, -0.0577)   # -0.05: m2_pfix/preg (main text); -0.0577: m2_pweak (same prior as here)

d <- read.csv(DATA, check.names = TRUE, stringsAsFactors = FALSE)
num <- function(x) suppressWarnings(as.numeric(x))
for (col in c("Early.Sample.N","Recent.Sample.N","Early.Diversity","Recent.Diversity","ES.Early.SD","ES.Recent.SD")) d[[col]] <- num(d[[col]])
imp <- d %>% filter(Diversity.Type.Group %in% c("Group1","Group2","Group3"), Early.Diversity > 0, Recent.Diversity > 0) %>%
  group_by(Diversity.Type.Group) %>% summarise(med_e = median(ES.Early.SD[ES.Early.SD > 0], na.rm=TRUE), med_r = median(ES.Recent.SD[ES.Recent.SD > 0], na.rm=TRUE), .groups="drop")
d <- d %>% left_join(imp, by="Diversity.Type.Group") %>%
  mutate(SD_early = ifelse(is.na(ES.Early.SD) | ES.Early.SD <= 0, med_e, ES.Early.SD), SD_recent = ifelse(is.na(ES.Recent.SD) | ES.Recent.SD <= 0, med_r, ES.Recent.SD))

## clean pi/He subset (dfpici) -> Shaw rows; verify mapping
ci <- read.csv(file.path("..", "tmp", "dfpici_locise.csv"), stringsAsFactors = FALSE)
x <- d[ci$observation, ]
stopifnot(all(x$PaperID == ci$PaperID), all(x$Binomen.rotl == ci$Binomen.rotl), all(abs(x$Early.Diversity - ci$Early.Diversity) < 1e-9))
ci$RowID <- x$RowID; ci$SD_early <- x$SD_early; ci$SD_recent <- x$SD_recent

compute_hedges <- function(M1, M2, SD1, SD2, N1, N2) { pooled <- pmax(sqrt(((N1-1)*SD1^2 + (N2-1)*SD2^2)/(N1+N2-2)), 1e-9)
  g <- (1 - 3/(4*(N1+N2) - 9)) * (M2 - M1)/pooled; list(g = g, var = (N1+N2)/(N1*N2) + g^2/(2*(N1+N2-2))) }
prior <- list(R = list(V = 1, nu = 0.002), G = list(G1 = list(V = 1, nu = 0.002)))
fit_int <- function(y, v, paper, seed) { set.seed(seed)
  df <- data.frame(y = y, v = v, PaperID = factor(paper)); df <- df[is.finite(df$y) & is.finite(df$v) & df$v > 0, ]
  m <- MCMCglmm(y ~ 1, random = ~PaperID, mev = df$v, data = df, prior = prior, nitt = NITT, burnin = BURN, thin = THIN, verbose = FALSE)
  s <- m$Sol[, "(Intercept)"]; hp <- coda::HPDinterval(s)
  c(mean = mean(s), lo = unname(hp[1]), hi = unname(hp[2]), pMCMC = 2*min(mean(s > 0), mean(s < 0)), n = nrow(df)) }

## sweep: decline cells only (change_c <= 0), reps 0..NREP-1
sim_files <- list.files(file.path(NGL,"tmp"), pattern = "^micro_sweep_Ne.*\\.csv$", full.names = TRUE)
sim <- do.call(rbind, lapply(sim_files, function(f) { s <- read.csv(f, stringsAsFactors = FALSE)
  s[s$change_c <= 0 & s$rep < NREP, c("RowID","Ne_anc","change_c","rep","He_early_sim","He_recent_sim")] }))
meta <- ci %>% select(RowID, PaperID, Early.Diversity, Early.Sample.N, Recent.Sample.N, SE.Percent.Change, SD_early, SD_recent)
m <- sim %>% filter(is.finite(He_early_sim), is.finite(He_recent_sim), He_early_sim > 1e-9) %>% inner_join(meta, by = "RowID") %>%
  mutate(sim_delta = (He_recent_sim - He_early_sim)/He_early_sim, synth_recent = Early.Diversity*(1 + sim_delta),
         pct = 100*sim_delta, vpct = SE.Percent.Change^2)
es <- compute_hedges(m$Early.Diversity, m$synth_recent, m$SD_early, m$SD_recent, m$Early.Sample.N, m$Recent.Sample.N)
m$g <- es$g; m$varg <- es$var
cat(sprintf("Clean rows in sweep: %d of %d\n", n_distinct(m$RowID), nrow(ci)))

## observed reference on the same 901 rows and on all 916 (should reproduce Table S5 m2_pweak)
o901 <- ci[ci$RowID %in% unique(m$RowID), ]
obs <- rbind(
  c(set = 916, pct = fit_int(ci$Percent.Change, ci$SE.Percent.Change^2, ci$PaperID, 1)[c("mean","lo","hi","n")],
    g = fit_int(ci$HedgesG, ci$HedgesG.err^2, ci$PaperID, 2)[c("mean","lo","hi")]),
  c(set = 901, pct = fit_int(o901$Percent.Change, o901$SE.Percent.Change^2, o901$PaperID, 3)[c("mean","lo","hi","n")],
    g = fit_int(o901$HedgesG, o901$HedgesG.err^2, o901$PaperID, 4)[c("mean","lo","hi")]))
cat("\nObserved MCMCglmm (Shaw columns for g):\n"); print(obs, digits = 3)

cells <- m %>% distinct(Ne_anc, change_c, rep) %>% arrange(Ne_anc, desc(change_c), rep)
cat(sprintf("\nFitting %d synthetic datasets x 2 outcomes on %d cores\n", nrow(cells), NCORE))
res <- mclapply(seq_len(nrow(cells)), function(i) { z <- m[m$Ne_anc == cells$Ne_anc[i] & m$change_c == cells$change_c[i] & m$rep == cells$rep[i], ]
  fp <- fit_int(z$pct, z$vpct, z$PaperID, 10000 + i); fg <- c(mean = NA_real_, lo = NA_real_, hi = NA_real_, pMCMC = NA_real_)  # E0: g disabled
  data.frame(Ne_anc = cells$Ne_anc[i], change_c = cells$change_c[i], rep = cells$rep[i], N = fp["n"],
             pct_mean_rows = mean(z$pct), pct_mcmc = fp["mean"], pct_mcmc_lo = fp["lo"], pct_mcmc_hi = fp["hi"], pct_mcmc_p = fp["pMCMC"],
             g_mcmc = fg["mean"], g_mcmc_lo = fg["lo"], g_mcmc_hi = fg["hi"], g_mcmc_p = fg["pMCMC"]) }, mc.cores = NCORE, mc.preschedule = FALSE)
bad <- vapply(res, function(r) !is.data.frame(r), logical(1)); if (any(bad)) { cat("Failed fits:", sum(bad), "\n"); print(res[bad][1]) }
res <- do.call(rbind, res[!bad]); rownames(res) <- NULL
write.csv(res, file.path(NGL, "tmp/mcmc_isoline_clean_v2_perfit_locise.csv"), row.names = FALSE)

summ <- res %>% group_by(Ne_anc, change_c) %>%
  summarise(n_fits = n(), N_rows = median(N), pct_intercept_mean = mean(pct_mcmc), pct_lo = min(pct_mcmc), pct_hi = max(pct_mcmc),
            pct_intercept_sd = sd(pct_mcmc), frac_pct_sig = mean(pct_mcmc_p < 0.05), frac_pct_le_ref = mean(pct_mcmc <= REF_PCT),
            g_intercept_mean = mean(g_mcmc), g_lo = min(g_mcmc), g_hi = max(g_mcmc), frac_g_sig = mean(g_mcmc_p < 0.05), .groups = "drop") %>%
  arrange(Ne_anc, desc(change_c)) %>% mutate(decline_pct = -100*change_c)
write.csv(summ, file.path(NGL, "tmp/mcmc_isoline_clean_v2_locise.csv"), row.names = FALSE)
cat("\nPer cell (pct_lo/pct_hi and g_lo/g_hi = min/max over fits):\n"); print(as.data.frame(summ), digits = 3)

## iso-line: first crossing of the reference by the mean curve, linear interpolation in decline %
iso <- function(x, y, ref) { o <- order(x); x <- x[o]; y <- y[o]
  if (y[1] <= ref) return(x[1]); i <- which(y <= ref)[1]; if (is.na(i)) return(NA_real_)
  x[i-1] + (ref - y[i-1])*(x[i] - x[i-1])/(y[i] - y[i-1]) }
iso_tab <- do.call(rbind, lapply(sort(unique(summ$Ne_anc)), function(ne) { s <- summ[summ$Ne_anc == ne, ]
  data.frame(Ne_anc = ne,
             decline_at_pct_m1.40 = iso(s$decline_pct, s$pct_intercept_mean, REF_PCT),
             decline_at_g_m0.050  = iso(s$decline_pct, s$g_intercept_mean, REF_G[1]),
             decline_at_g_m0.0577 = iso(s$decline_pct, s$g_intercept_mean, REF_G[2]),
             pct_at_max_decline = s$pct_intercept_mean[which.max(s$decline_pct)],
             g_at_max_decline = s$g_intercept_mean[which.max(s$decline_pct)]) }))
iso_tab$obs_pct_mcmc_901 <- obs[2, "pct.mean"]; iso_tab$obs_g_mcmc_901 <- obs[2, "g.mean"]
iso_tab$decline_at_obs_pct_901 <- sapply(iso_tab$Ne_anc, function(ne) { s <- summ[summ$Ne_anc == ne, ]; iso(s$decline_pct, s$pct_intercept_mean, obs[2, "pct.mean"]) })
iso_tab$decline_at_obs_g_901 <- sapply(iso_tab$Ne_anc, function(ne) { s <- summ[summ$Ne_anc == ne, ]; iso(s$decline_pct, s$g_intercept_mean, obs[2, "g.mean"]) })
write.csv(iso_tab, file.path(NGL, "tmp/mcmc_isoline_clean_v2_summary_locise.csv"), row.names = FALSE)
cat("\nIso-lines (true uniform decline %; NA = not reached by 99%):\n"); print(iso_tab, digits = 3)
cat(sprintf("\nRuntime: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
