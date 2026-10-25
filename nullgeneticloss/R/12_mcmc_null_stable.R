## 12_mcmc_null_stable.R  (F4, 2026-10-24)
## Null distribution of the Shaw-style MCMCglmm intercept (Hedges' g and % change) when the
## meta-regression is fitted to each STABLE-population replicate of the matched SMM
## simulation (sim_msprime_micro.py; Ne_anc in {100,500,2000,10000}, change_c = 0, 15 reps),
## using the same per-row SDs (ES.Early.SD/ES.Recent.SD), sample sizes and PaperID structure
## as the real rows. The observed MCMCglmm intercepts on the SAME rows are fitted alongside.
## Purpose: compare like with like (the Text S2 estimate is an MCMCglmm intercept).
## Output (new file): tmp/mcmc_null_stable_v2.csv.  Run from nullgeneticloss/ root.
suppressPackageStartupMessages({ library(dplyr); library(MCMCglmm); library(parallel) })
NGL <- "."; DATA <- file.path("..", "Supporting Data 3 (systematic review dataset)- Final Dataset.csv")
d <- read.csv(DATA, check.names = TRUE, stringsAsFactors = FALSE)
num <- function(x) suppressWarnings(as.numeric(x))
for (col in c("Early.Sample.N","Recent.Sample.N","Early.Diversity","Recent.Diversity","ES.Early.SD","ES.Recent.SD")) d[[col]] <- num(d[[col]])
imp <- d %>% filter(Diversity.Type.Group %in% c("Group1","Group2","Group3"), Early.Diversity > 0, Recent.Diversity > 0) %>%
  group_by(Diversity.Type.Group) %>% summarise(med_e = median(ES.Early.SD[ES.Early.SD > 0], na.rm=TRUE), med_r = median(ES.Recent.SD[ES.Recent.SD > 0], na.rm=TRUE), .groups="drop")
d <- d %>% left_join(imp, by="Diversity.Type.Group") %>%
  mutate(SD_early = ifelse(is.na(ES.Early.SD) | ES.Early.SD <= 0, med_e, ES.Early.SD), SD_recent = ifelse(is.na(ES.Recent.SD) | ES.Recent.SD <= 0, med_r, ES.Recent.SD))
compute_hedges <- function(M1, M2, SD1, SD2, N1, N2) { pooled <- pmax(sqrt(((N1-1)*SD1^2 + (N2-1)*SD2^2)/(N1+N2-2)), 1e-9)
  g <- (1 - 3/(4*(N1+N2) - 9)) * (M2 - M1)/pooled; list(g = g, var = (N1+N2)/(N1*N2) + g^2/(2*(N1+N2-2))) }
pct_var <- function(M1, SD1, SD2, N1, N2) (100*sqrt(SD1^2/N1 + SD2^2/N2)/M1)^2   # delta-method SE of % change, squared
prior <- list(R = list(V = 1, nu = 0.002), G = list(G1 = list(V = 1, nu = 0.002)))
fit_int <- function(y, v, paper, seed) { set.seed(seed)
  df <- data.frame(y = y, v = v, PaperID = factor(paper)); df <- df[is.finite(df$y) & is.finite(df$v) & df$v > 0, ]
  m <- MCMCglmm(y ~ 1, random = ~PaperID, mev = df$v, data = df, prior = prior, nitt = 13000, burnin = 3000, thin = 10, verbose = FALSE)
  s <- m$Sol[, "(Intercept)"]; hp <- coda::HPDinterval(s)
  c(mean = mean(s), lo = unname(hp[1]), hi = unname(hp[2]), pMCMC = 2*min(mean(s > 0), mean(s < 0)), n = nrow(df)) }
sim_files <- list.files(file.path(NGL,"tmp"), pattern = "^micro_sweep_Ne.*\\.csv$", full.names = TRUE)
sim <- do.call(rbind, lapply(sim_files, function(f) { s <- read.csv(f, stringsAsFactors = FALSE); s[s$change_c == 0, ] }))
## keep only simulation columns before joining the data (sim also carries PaperID etc.)
sim <- sim[, c("RowID", "Ne_anc", "change_c", "rep", "He_early_sim", "He_recent_sim")]
meta <- d %>% select(RowID, PaperID, Early.Sample.N, Recent.Sample.N, Early.Diversity, Recent.Diversity, SD_early, SD_recent)
m <- sim %>% filter(is.finite(He_early_sim), is.finite(He_recent_sim), He_early_sim > 1e-9) %>% inner_join(meta, by = "RowID") %>%
  mutate(synth_recent = Early.Diversity * (1 + (He_recent_sim - He_early_sim)/He_early_sim))
es <- compute_hedges(m$Early.Diversity, m$synth_recent, m$SD_early, m$SD_recent, m$Early.Sample.N, m$Recent.Sample.N)
m$g <- es$g; m$varg <- es$var; m$pct <- 100*(m$synth_recent - m$Early.Diversity)/m$Early.Diversity
m$vpct <- pct_var(m$Early.Diversity, m$SD_early, m$SD_recent, m$Early.Sample.N, m$Recent.Sample.N)
m <- m[is.finite(m$g) & is.finite(m$varg) & m$varg > 0 & is.finite(m$pct) & abs(m$pct) < 1000, ]
cells <- m %>% distinct(Ne_anc, rep) %>% arrange(Ne_anc, rep)
cat(sprintf("Fitting %d stable replicates x 2 outcomes with %d cores\n", nrow(cells), min(8, detectCores())))
res <- mclapply(seq_len(nrow(cells)), function(i) { z <- m[m$Ne_anc == cells$Ne_anc[i] & m$rep == cells$rep[i], ]
  fg <- fit_int(z$g, z$varg, z$PaperID, 1000 + i); fp <- fit_int(z$pct, z$vpct, z$PaperID, 2000 + i)
  data.frame(kind = "simulated_stable", Ne_anc = cells$Ne_anc[i], rep = cells$rep[i], N = fg["n"],
             mcmc_g = fg["mean"], mcmc_g_lo = fg["lo"], mcmc_g_hi = fg["hi"], mcmc_g_p = fg["pMCMC"],
             mcmc_pct = fp["mean"], mcmc_pct_lo = fp["lo"], mcmc_pct_hi = fp["hi"], mcmc_pct_p = fp["pMCMC"]) }, mc.cores = min(8, detectCores()))
res <- do.call(rbind, res)
## observed, same rows
o <- meta %>% filter(RowID %in% unique(sim$RowID))
eo <- compute_hedges(o$Early.Diversity, o$Recent.Diversity, o$SD_early, o$SD_recent, o$Early.Sample.N, o$Recent.Sample.N)
o$g <- eo$g; o$varg <- eo$var; o$pct <- 100*(o$Recent.Diversity - o$Early.Diversity)/o$Early.Diversity
o$vpct <- pct_var(o$Early.Diversity, o$SD_early, o$SD_recent, o$Early.Sample.N, o$Recent.Sample.N)
o <- o[is.finite(o$g) & is.finite(o$varg) & o$varg > 0 & is.finite(o$pct) & abs(o$pct) < 1000, ]
fg <- fit_int(o$g, o$varg, o$PaperID, 1); fp <- fit_int(o$pct, o$vpct, o$PaperID, 2)
obs <- data.frame(kind = "observed_same_rows", Ne_anc = NA, rep = NA, N = fg["n"], mcmc_g = fg["mean"], mcmc_g_lo = fg["lo"], mcmc_g_hi = fg["hi"], mcmc_g_p = fg["pMCMC"],
                  mcmc_pct = fp["mean"], mcmc_pct_lo = fp["lo"], mcmc_pct_hi = fp["hi"], mcmc_pct_p = fp["pMCMC"])
out <- rbind(res, obs); rownames(out) <- NULL
write.csv(out, file.path(NGL, "tmp/mcmc_null_stable_v2.csv"), row.names = FALSE)
cat("\nObserved (same rows): "); print(obs, digits = 3)
cat("\nStable-null MCMCglmm intercept by Ne:\n")
print(as.data.frame(res %>% group_by(Ne_anc) %>% summarise(n = n(), g_mean = mean(mcmc_g), g_lo = quantile(mcmc_g, .025), g_hi = quantile(mcmc_g, .975),
       frac_g_sig = mean(mcmc_g_p < 0.05), pct_mean = mean(mcmc_pct), pct_lo = quantile(mcmc_pct, .025), pct_hi = quantile(mcmc_pct, .975), frac_pct_sig = mean(mcmc_pct_p < 0.05))), digits = 3)
cat(sprintf("\nfrac stable reps with MCMC g <= observed (%.3f): %.3f ; with MCMC pct <= observed (%.2f): %.3f\n", obs$mcmc_g, mean(res$mcmc_g <= obs$mcmc_g), obs$mcmc_pct, mean(res$mcmc_pct <= obs$mcmc_pct)))
cat("Wrote tmp/mcmc_null_stable_v2.csv\n")
