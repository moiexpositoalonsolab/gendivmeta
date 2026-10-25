## 12b_mcmc_null_stable_perlocus.R  (A4, 2026-10-24)
## Copy of 12_mcmc_null_stable.R for the Hedges' g outcome only, with Shaw's PER-LOCUS sample sizes
## (n1 = ES.Early.N, n2 = ES.Recent.N; fallback N.Loci) in g and in its sampling variance; mev = that
## VARIANCE (not squared). DECISIONS.md G1/G2. The % outcome does not depend on this change
## (its variance uses the SE-type columns and individuals exactly as in 12_), so the % columns are copied
## from tmp/mcmc_null_stable_v2.csv (column scale_note says so). Same prior, chain length, seeds as 12_.
## Output (new file): tmp/mcmc_null_stable_v3.csv.  Run from nullgeneticloss/ root.
suppressPackageStartupMessages({ library(dplyr); library(MCMCglmm); library(parallel) })
NGL <- "."; DATA <- file.path("..", "Supporting Data 3 (systematic review dataset)- Final Dataset.csv")
d <- read.csv(DATA, check.names = TRUE, stringsAsFactors = FALSE)
num <- function(x) suppressWarnings(as.numeric(x))
for (col in c("Early.Sample.N","Recent.Sample.N","Early.Diversity","Recent.Diversity","ES.Early.SD","ES.Recent.SD","ES.Early.N","ES.Recent.N","N.Loci","HedgesG","HedgesG.err")) d[[col]] <- num(d[[col]])
d <- d %>% mutate(fb_n = !(is.finite(ES.Early.N) & ES.Early.N > 0 & is.finite(ES.Recent.N) & ES.Recent.N > 0),
                  n1_pl = ifelse(fb_n, N.Loci, ES.Early.N), n2_pl = ifelse(fb_n, N.Loci, ES.Recent.N))
imp <- d %>% filter(Diversity.Type.Group %in% c("Group1","Group2","Group3"), Early.Diversity > 0, Recent.Diversity > 0) %>%
  group_by(Diversity.Type.Group) %>% summarise(med_e = median(ES.Early.SD[ES.Early.SD > 0], na.rm=TRUE), med_r = median(ES.Recent.SD[ES.Recent.SD > 0], na.rm=TRUE), .groups="drop")
d <- d %>% left_join(imp, by="Diversity.Type.Group") %>%
  mutate(SD_early = ifelse(is.na(ES.Early.SD) | ES.Early.SD <= 0, med_e, ES.Early.SD), SD_recent = ifelse(is.na(ES.Recent.SD) | ES.Recent.SD <= 0, med_r, ES.Recent.SD))
compute_hedges <- function(M1, M2, SD1, SD2, N1, N2) { pooled <- pmax(sqrt(((N1-1)*SD1^2 + (N2-1)*SD2^2)/(N1+N2-2)), 1e-9)
  g <- (1 - 3/(4*(N1+N2) - 9)) * (M2 - M1)/pooled; list(g = g, var = (N1+N2)/(N1*N2) + g^2/(2*(N1+N2-2))) }
prior <- list(R = list(V = 1, nu = 0.002), G = list(G1 = list(V = 1, nu = 0.002)))
fit_int <- function(y, v, paper, seed) { set.seed(seed)
  df <- data.frame(y = y, v = v, PaperID = factor(paper)); df <- df[is.finite(df$y) & is.finite(df$v) & df$v > 0, ]
  m <- MCMCglmm(y ~ 1, random = ~PaperID, mev = df$v, data = df, prior = prior, nitt = 13000, burnin = 3000, thin = 10, verbose = FALSE)
  s <- m$Sol[, "(Intercept)"]; hp <- coda::HPDinterval(s)
  c(mean = mean(s), lo = unname(hp[1]), hi = unname(hp[2]), pMCMC = 2*min(mean(s > 0), mean(s < 0)), n = nrow(df)) }
sim_files <- list.files(file.path(NGL,"tmp"), pattern = "^micro_sweep_Ne.*\\.csv$", full.names = TRUE)
sim <- do.call(rbind, lapply(sim_files, function(f) { s <- read.csv(f, stringsAsFactors = FALSE); s[s$change_c == 0, ] }))
sim <- sim[, c("RowID", "Ne_anc", "change_c", "rep", "He_early_sim", "He_recent_sim")]
meta <- d %>% select(RowID, PaperID, n1_pl, n2_pl, fb_n, Early.Diversity, Recent.Diversity, SD_early, SD_recent, HedgesG, HedgesG.err)
cat(sprintf("Simulated rows using N.Loci fallback: %d\n", sum(meta$fb_n[meta$RowID %in% unique(sim$RowID)])))
m <- sim %>% filter(is.finite(He_early_sim), is.finite(He_recent_sim), He_early_sim > 1e-9) %>% inner_join(meta, by = "RowID") %>%
  mutate(synth_recent = Early.Diversity * (1 + (He_recent_sim - He_early_sim)/He_early_sim))
es <- compute_hedges(m$Early.Diversity, m$synth_recent, m$SD_early, m$SD_recent, m$n1_pl, m$n2_pl)
m$g <- es$g; m$varg <- es$var; m$pct <- 100*(m$synth_recent - m$Early.Diversity)/m$Early.Diversity
m <- m[is.finite(m$g) & is.finite(m$varg) & m$varg > 0 & is.finite(m$pct) & abs(m$pct) < 1000, ]
cells <- m %>% distinct(Ne_anc, rep) %>% arrange(Ne_anc, rep)
cat(sprintf("Fitting %d stable replicates (g only) with %d cores\n", nrow(cells), min(8, detectCores())))
res <- mclapply(seq_len(nrow(cells)), function(i) { z <- m[m$Ne_anc == cells$Ne_anc[i] & m$rep == cells$rep[i], ]
  fg <- fit_int(z$g, z$varg, z$PaperID, 1000 + i)
  data.frame(kind = "simulated_stable", Ne_anc = cells$Ne_anc[i], rep = cells$rep[i], N = fg["n"],
             mcmc_g = fg["mean"], mcmc_g_lo = fg["lo"], mcmc_g_hi = fg["hi"], mcmc_g_p = fg["pMCMC"]) }, mc.cores = min(8, detectCores()))
res <- do.call(rbind, res)
## observed, same rows: recomputed per-locus g/var, and Shaw's own columns with mev = HedgesG.err
o <- meta %>% filter(RowID %in% unique(sim$RowID))
eo <- compute_hedges(o$Early.Diversity, o$Recent.Diversity, o$SD_early, o$SD_recent, o$n1_pl, o$n2_pl)
o$g <- eo$g; o$varg <- eo$var; o$pct <- 100*(o$Recent.Diversity - o$Early.Diversity)/o$Early.Diversity
o <- o[is.finite(o$g) & is.finite(o$varg) & o$varg > 0 & is.finite(o$pct) & abs(o$pct) < 1000, ]
fg <- fit_int(o$g, o$varg, o$PaperID, 1)
fs <- fit_int(o$HedgesG, o$HedgesG.err, o$PaperID, 3)
obs <- rbind(data.frame(kind = "observed_same_rows", Ne_anc = NA, rep = NA, N = fg["n"], mcmc_g = fg["mean"], mcmc_g_lo = fg["lo"], mcmc_g_hi = fg["hi"], mcmc_g_p = fg["pMCMC"]),
             data.frame(kind = "observed_same_rows_ShawColumns_mevErr", Ne_anc = NA, rep = NA, N = fs["n"], mcmc_g = fs["mean"], mcmc_g_lo = fs["lo"], mcmc_g_hi = fs["hi"], mcmc_g_p = fs["pMCMC"]))
out <- rbind(res, obs); rownames(out) <- NULL
## % columns from v2 (unaffected by the n change)
v2 <- read.csv(file.path(NGL, "tmp/mcmc_null_stable_v2.csv"), stringsAsFactors = FALSE)
pc <- v2[, c("kind","Ne_anc","rep","mcmc_pct","mcmc_pct_lo","mcmc_pct_hi","mcmc_pct_p")]
out <- left_join(out, pc, by = c("kind","Ne_anc","rep"))
out$scale_note <- ifelse(out$kind == "observed_same_rows_ShawColumns_mevErr",
  "g = Shaw HedgesG column, mev = HedgesG.err (variance); no % fit",
  "g refit v3 with per-locus n (ES.*.N), mev = sampling variance; mcmc_pct* copied from mcmc_null_stable_v2.csv (unaffected)")
write.csv(out, file.path(NGL, "tmp/mcmc_null_stable_v3.csv"), row.names = FALSE)
cat("\nObserved (same rows): \n"); print(obs, digits = 3)
cat("\nStable-null MCMCglmm g intercept by Ne:\n")
print(as.data.frame(res %>% group_by(Ne_anc) %>% summarise(n = n(), g_mean = mean(mcmc_g), g_lo = quantile(mcmc_g, .025), g_hi = quantile(mcmc_g, .975),
       g_min = min(mcmc_g), g_max = max(mcmc_g), frac_g_sig = mean(mcmc_g_p < 0.05))), digits = 3)
cat(sprintf("\nAll 60: 95%% range %.4f to %.4f; min %.4f max %.4f; frac sig %.3f\n", quantile(res$mcmc_g,.025), quantile(res$mcmc_g,.975), min(res$mcmc_g), max(res$mcmc_g), mean(res$mcmc_g_p < 0.05)))
cat(sprintf("frac stable reps with MCMC g <= observed (%.4f): %.3f ; <= observed ShawColumns (%.4f): %.3f\n", obs$mcmc_g[1], mean(res$mcmc_g <= obs$mcmc_g[1]), obs$mcmc_g[2], mean(res$mcmc_g <= obs$mcmc_g[2])))
cat("Wrote tmp/mcmc_null_stable_v3.csv\n")
