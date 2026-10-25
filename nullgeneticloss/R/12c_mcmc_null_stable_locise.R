## 12c_mcmc_null_stable_locise.R  (E2, 2026-10-25)
## Stable-population null of the Text S2 MCMCglmm % intercept (m2_pweak: Percent.Change ~ 1, random = ~PaperID,
## mev = SE^2, prior R/G V = 1, nu = 0.002) on the 901 clean pi/He rows that have matched SMM draws, with the
## LOCI-BASED per-row SE (E0: ../tmp/dfpici_locise.csv; SE.Percent.Change = 100 sqrt(SE_e^2 + SE_r^2)/Early,
## SE_t = ES.t.SD / sqrt(ES.t.N)). Companion to 12_ (all simulated rows, individuals-based delta-method SE) and to
## 14_*_locise (decline sweep). Each stable draw (change_c = 0) gives Percent.Change = 100 * sim_delta per row; the
## SE is the row's observed SE (it does not depend on the recent value). Rows mapped to Shaw RowID as in 14_.
## Fits: (a) the 60 sweep cells (Ne 100/500/2000/10000 x reps 0-14), loci-based SE           [primary: "60-fit range"]
##       (b) the same 60 cells with the individuals-based SE on the same rows (SE.Percent.Change.individuals)
##       (c) the 240 extra stable cells (micro_stable_Ne*_reps60.csv, 60 reps x 4 Ne), loci-based SE   [extended range]
## Observed intercepts fitted alongside with identical settings: same 901 rows (both conventions) and all 916 rows (loci).
## Chains: nitt 23000, burnin 3000, thin 20 (as 14_; 12_ used 13000/3000/10). Seeds fixed per fit.
## Outputs (new): tmp/mcmc_null_stable_locise.csv (per fit), tmp/mcmc_null_stable_locise_summary.csv.
## Run from nullgeneticloss/ root:  NCORE=4 Rscript R/12c_mcmc_null_stable_locise.R
suppressPackageStartupMessages({ library(dplyr); library(MCMCglmm); library(parallel) })
t0 <- Sys.time(); NCORE <- as.integer(Sys.getenv("NCORE", "4")); NITT <- 23000; BURN <- 3000; THIN <- 20
DATA <- file.path("..", "Supporting Data 3 (systematic review dataset)- Final Dataset.csv")
d <- read.csv(DATA, check.names = TRUE, stringsAsFactors = FALSE); d$RowID <- as.character(d$RowID)
ci <- read.csv(file.path("..", "tmp", "dfpici_locise.csv"), check.names = TRUE, stringsAsFactors = FALSE)
x <- d[ci$observation, ]
stopifnot(all(x$PaperID == ci$PaperID), all(x$Binomen.rotl == ci$Binomen.rotl), all(abs(x$Early.Diversity - ci$Early.Diversity) < 1e-9))
ci$RowID <- x$RowID
prior <- list(R = list(V = 1, nu = 0.002), G = list(G1 = list(V = 1, nu = 0.002)))
fit_int <- function(y, v, paper, seed) { set.seed(seed)
  df <- data.frame(y = y, v = v, PaperID = factor(paper)); df <- df[is.finite(df$y) & is.finite(df$v) & df$v > 0, ]
  mm <- MCMCglmm(y ~ 1, random = ~PaperID, mev = df$v, data = df, prior = prior, nitt = NITT, burnin = BURN, thin = THIN, verbose = FALSE)
  s <- mm$Sol[, "(Intercept)"]; hp <- coda::HPDinterval(s)
  c(mean = mean(s), lo = unname(hp[1]), hi = unname(hp[2]), pMCMC = 2 * min(mean(s > 0), mean(s < 0)), n = nrow(df)) }
read_stable <- function(f, maxrep = Inf) { s <- read.csv(f, stringsAsFactors = FALSE)
  s <- s[s$change_c == 0 & s$rep < maxrep, c("RowID", "Ne_anc", "rep", "He_early_sim", "He_recent_sim")]; s$source <- basename(f); s$RowID <- as.character(s$RowID); s }
sweep <- do.call(rbind, lapply(list.files("tmp", pattern = "^micro_sweep_Ne[0-9]+[.]csv$", full.names = TRUE), read_stable, maxrep = 15))
extra <- do.call(rbind, lapply(list.files("tmp", pattern = "^micro_stable_Ne[0-9]+_reps60[.]csv$", full.names = TRUE), read_stable))
meta <- ci %>% select(RowID, PaperID, SE.Percent.Change, SE.Percent.Change.individuals)
mk <- function(sim) sim %>% filter(is.finite(He_early_sim), is.finite(He_recent_sim), He_early_sim > 1e-9) %>% inner_join(meta, by = "RowID") %>%
  mutate(pct = 100 * (He_recent_sim - He_early_sim) / He_early_sim) %>% filter(is.finite(pct), abs(pct) < 1000)
ms <- mk(sweep); me <- mk(extra)
rows901 <- unique(ms$RowID)
cat(sprintf("clean rows with sweep draws: %d (of %d); with extra draws: %d; sweep cells %d; extra cells %d\n", length(rows901), nrow(ci), n_distinct(me$RowID),
            nrow(distinct(ms, source, Ne_anc, rep)), nrow(distinct(me, source, Ne_anc, rep))))
o901 <- ci[ci$RowID %in% rows901, ]
obs <- bind_rows(
  data.frame(kind = "observed", convention = "loci", source = "dfpici_locise_901", Ne_anc = NA, rep = NA, pct_mean_rows = mean(o901$Percent.Change), as.list(fit_int(o901$Percent.Change, o901$SE.Percent.Change^2, o901$PaperID, 1))),
  data.frame(kind = "observed", convention = "individuals", source = "dfpici_locise_901", Ne_anc = NA, rep = NA, pct_mean_rows = mean(o901$Percent.Change), as.list(fit_int(o901$Percent.Change, o901$SE.Percent.Change.individuals^2, o901$PaperID, 2))),
  data.frame(kind = "observed", convention = "loci", source = "dfpici_locise_916", Ne_anc = NA, rep = NA, pct_mean_rows = mean(ci$Percent.Change), as.list(fit_int(ci$Percent.Change, ci$SE.Percent.Change^2, ci$PaperID, 3))),
  data.frame(kind = "observed", convention = "individuals", source = "dfpici_locise_916", Ne_anc = NA, rep = NA, pct_mean_rows = mean(ci$Percent.Change), as.list(fit_int(ci$Percent.Change, ci$SE.Percent.Change.individuals^2, ci$PaperID, 4))))
cat("\nObserved:\n"); print(obs, digits = 3)
cells <- bind_rows(ms %>% distinct(source, Ne_anc, rep) %>% mutate(convention = "loci", set = "sweep15"),
                   ms %>% distinct(source, Ne_anc, rep) %>% mutate(convention = "individuals", set = "sweep15"),
                   me %>% distinct(source, Ne_anc, rep) %>% mutate(convention = "loci", set = "extra60")) %>% arrange(set, convention, Ne_anc, rep)
cat(sprintf("\nFitting %d stable datasets on %d cores\n", nrow(cells), NCORE))
res <- mclapply(seq_len(nrow(cells)), function(i) { cc <- cells[i, ]; dat <- if (cc$set == "sweep15") ms else me
  z <- dat[dat$source == cc$source & dat$Ne_anc == cc$Ne_anc & dat$rep == cc$rep, ]
  v <- if (cc$convention == "loci") z$SE.Percent.Change^2 else z$SE.Percent.Change.individuals^2
  f <- fit_int(z$pct, v, z$PaperID, 5000 + i)
  data.frame(kind = "simulated_stable", convention = cc$convention, source = cc$set, Ne_anc = cc$Ne_anc, rep = cc$rep, pct_mean_rows = mean(z$pct), as.list(f)) },
  mc.cores = NCORE, mc.preschedule = FALSE)
bad <- vapply(res, function(r) !is.data.frame(r), logical(1)); if (any(bad)) { cat("Failed fits:", sum(bad), "\n"); print(res[bad][1]) }
res <- bind_rows(res[!bad])
out <- bind_rows(res, obs); rownames(out) <- NULL
out$settings <- sprintf("nitt %d burnin %d thin %d; prior R/G V=1 nu=0.002; random ~PaperID; mev = SE^2", NITT, BURN, THIN)
write.csv(out, "tmp/mcmc_null_stable_locise.csv", row.names = FALSE)
obs_ref <- function(conv) obs$mean[obs$convention == conv & obs$source == "dfpici_locise_901"]
summ <- function(r, conv) { o <- obs_ref(conv)
  data.frame(n_fits = nrow(r), mean = mean(r$mean), sd = sd(r$mean), q025 = quantile(r$mean, .025), q975 = quantile(r$mean, .975), min = min(r$mean), max = max(r$mean),
             frac_sig = mean(r$pMCMC < 0.05), frac_neg_sig = mean(r$pMCMC < 0.05 & r$mean < 0), observed_901 = o, frac_null_le_observed = mean(r$mean <= o),
             z_observed = (o - mean(r$mean)) / sd(r$mean), mean_hpd_halfwidth = mean((r$hi - r$lo) / 2), row.names = NULL) }
S <- bind_rows(
  res %>% group_by(convention, source, Ne_anc) %>% group_modify(~ summ(.x, .y$convention)) %>% ungroup(),
  res %>% group_by(convention, source) %>% group_modify(~ summ(.x, .y$convention)) %>% ungroup() %>% mutate(Ne_anc = NA_real_),
  res %>% filter(convention == "loci") %>% group_by(convention) %>% group_modify(~ summ(.x, "loci")) %>% ungroup() %>% mutate(source = "sweep15+extra60", Ne_anc = NA_real_))
write.csv(S, "tmp/mcmc_null_stable_locise_summary.csv", row.names = FALSE)
cat("\n--- stable-null MCMCglmm % intercept ---\n"); print(as.data.frame(S %>% mutate(across(where(is.numeric), ~ round(.x, 4)))), row.names = FALSE)
cat(sprintf("\nDone in %.1f min. Wrote tmp/mcmc_null_stable_locise.csv, tmp/mcmc_null_stable_locise_summary.csv\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
