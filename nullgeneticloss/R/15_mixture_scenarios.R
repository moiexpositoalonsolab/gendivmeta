## 15_mixture_scenarios.R  (I6, 2026-10-24)
## Mixture forward map (answers R1 #7: "uniform decline of every population is a straw man").
## No new simulations: re-uses the SMM sweep tmp/micro_sweep_Ne{100,500,2000,10000}.csv
## (per Shaw row x change_c x 15 reps). For each Ne_anc, mixing fraction f and assignment rule,
## a fraction f of rows takes its draw from the COLLAPSE cell (change_c = -0.90 or -0.99, i.e. the
## population shrinks by 90/99% immediately after the early sample) and all other rows take the
## draw of the same replicate from the STABLE cell (change_c = 0).
## Assignment rules (applied WITHIN each analysed row set, so f is exact in that set):
##   A random rows (new seeded draw per replicate);
##   B the f rows with the most generations between samples (Shaw `Gen.interval` = sweep t_gen;
##     ties broken at random per replicate);
##   C rows of Red-List threatened species (Red.List.status in VU/EN/CR; random subset of them per
##     replicate; if f exceeds the threatened fraction, all threatened rows collapse and f is capped).
## Estimators (identical to 13_ and 14_):
##   (i) trimmed-mean % change (mean of per-row % with |%| < 200) on the 901 clean pi/He rows and on
##       all 2,301 sweep rows;
##   (ii) Shaw-style MCMCglmm intercept on the clean rows: Percent.Change ~ 1, random = ~PaperID,
##       mev = observed SE.Percent.Change^2, prior R/G V = 1, nu = 0.002; nitt 23000/3000/20.
## Anchors f = 0 (stable) and f = 1 (uniform collapse) are fitted too, for interpolation.
## Writes NEW files only: tmp/mixture_scenarios_v2_perfit.csv, tmp/mixture_scenarios_v2.csv,
## tmp/mixture_scenarios_v2_summary.csv, figs/mixture_scenarios_v2.{pdf,png}.
## Run from nullgeneticloss/ root:  /usr/local/bin/Rscript R/15_mixture_scenarios.R
suppressPackageStartupMessages({ library(dplyr); library(MCMCglmm); library(parallel); library(ggplot2) })
t0 <- Sys.time(); set.seed(20261024)
NGL <- "."; DATA <- file.path("..", "Supporting Data 3 (systematic review dataset)- Final Dataset.csv")
NREP <- 15; NCORE <- min(8, detectCores()); NITT <- 23000; BURN <- 3000; THIN <- 20
REF_PCT <- -1.40
FS <- c(0.02, 0.05, 0.10, 0.20, 0.50); COLLAPSE <- c(-0.90, -0.99); RULES <- c("A_random", "B_longest_interval", "C_threatened")

d <- read.csv(DATA, check.names = TRUE, stringsAsFactors = FALSE)
d$Gen.interval <- suppressWarnings(as.numeric(d$Gen.interval)); d$Early.Diversity <- suppressWarnings(as.numeric(d$Early.Diversity))
d$threatened <- d$Red.List.status %in% c("VU", "EN", "CR")

## clean pi/He rows (dfpici) -> Shaw RowID (mapping and check exactly as 14_)
ci <- read.csv(file.path("..", "tmp", "dfpici.csv"), stringsAsFactors = FALSE)
x <- d[ci$observation, ]
stopifnot(all(x$PaperID == ci$PaperID), all(x$Binomen.rotl == ci$Binomen.rotl), all(abs(x$Early.Diversity - ci$Early.Diversity) < 1e-9))
ci$RowID <- x$RowID

## sweep: stable + collapse cells, per-row % change of simulated He
sim_files <- list.files(file.path(NGL, "tmp"), pattern = "^micro_sweep_Ne.*\\.csv$", full.names = TRUE)
sim <- do.call(rbind, lapply(sim_files, function(f) { s <- read.csv(f, stringsAsFactors = FALSE)
  s[s$change_c %in% c(0, COLLAPSE) & s$rep < NREP, c("RowID", "Ne_anc", "change_c", "rep", "He_early_sim", "He_recent_sim")] }))
sim$pct <- with(sim, ifelse(is.finite(He_early_sim) & is.finite(He_recent_sim) & He_early_sim > 1e-9,
                            100*(He_recent_sim - He_early_sim)/He_early_sim, NA_real_))
sim$pct[!is.finite(sim$pct) | abs(sim$pct) >= 1000] <- NA   # 13_ filter
key <- function(r, ne, c, k) paste(r, ne, c, k)
PCT <- setNames(sim$pct, key(sim$RowID, sim$Ne_anc, sim$change_c, sim$rep))

rows_all <- sort(unique(sim$RowID))
rows_cl  <- intersect(ci$RowID, rows_all)
info <- d[match(rows_all, d$RowID), c("RowID", "Gen.interval", "threatened", "PaperID")]
se_cl <- ci$SE.Percent.Change[match(rows_cl, ci$RowID)]; paper_cl <- ci$PaperID[match(rows_cl, ci$RowID)]
cat(sprintf("Sweep rows: %d; clean pi/He rows in sweep: %d of %d\n", length(rows_all), length(rows_cl), nrow(ci)))
thr_frac <- c(all = mean(info$threatened), clean = mean(info$threatened[match(rows_cl, info$RowID)]))
cat(sprintf("Threatened (VU/EN/CR) fraction: all rows %.3f (%d), clean rows %.3f (%d)\n",
            thr_frac["all"], sum(info$threatened), thr_frac["clean"], sum(info$threatened[match(rows_cl, info$RowID)])))
gi_cl <- info$Gen.interval[match(rows_cl, info$RowID)]
cat("Generations between samples, clean rows: "); print(quantile(gi_cl, c(.5, .8, .9, .95, .98), na.rm = TRUE))

## collapse set for a row set
pick <- function(rows, f, rule, seed) { set.seed(seed); n <- length(rows); k <- round(f*n)
  if (k == 0) return(character(0)); if (k >= n) return(rows)
  ii <- info[match(rows, info$RowID), ]
  if (rule == "A_random") return(sample(rows, k))
  if (rule == "B_longest_interval") { gi <- ifelse(is.na(ii$Gen.interval), -Inf, ii$Gen.interval); return(rows[order(-gi, runif(n))[seq_len(k)]]) }
  if (rule == "C_threatened") { t <- rows[ii$threatened]; if (k >= length(t)) return(t); return(sample(t, k)) } }
mix_pct <- function(rows, S, ne, c, r) { y <- PCT[key(rows, ne, 0, r)]; inS <- rows %in% S; y[inS] <- PCT[key(rows[inS], ne, c, r)]; unname(y) }
trim <- function(y) { y <- y[is.finite(y)]; mean(y[abs(y) < 200]) }

prior <- list(R = list(V = 1, nu = 0.002), G = list(G1 = list(V = 1, nu = 0.002)))
fit_int <- function(y, v, paper, seed) { set.seed(seed)
  df <- data.frame(y = y, v = v, PaperID = factor(paper)); df <- df[is.finite(df$y) & is.finite(df$v) & df$v > 0, ]
  m <- MCMCglmm(y ~ 1, random = ~PaperID, mev = df$v, data = df, prior = prior, nitt = NITT, burnin = BURN, thin = THIN, verbose = FALSE)
  s <- m$Sol[, "(Intercept)"]; hp <- coda::HPDinterval(s)
  c(mean = mean(s), lo = unname(hp[1]), hi = unname(hp[2]), pMCMC = 2*min(mean(s > 0), mean(s < 0)), n = nrow(df)) }

## task list in priority order: (1) A,B at -0.90 + anchors; (2) C at -0.90; (3) everything at -0.99
NES <- sort(unique(sim$Ne_anc))
tk <- rbind(expand.grid(rep = 0:(NREP-1), f = FS, rule = c("A_random", "B_longest_interval"), collapse = -0.90, Ne_anc = NES, prio = 1, stringsAsFactors = FALSE),
            expand.grid(rep = 0:(NREP-1), f = c(0, 1), rule = "anchor", collapse = COLLAPSE, Ne_anc = NES, prio = 1, stringsAsFactors = FALSE),
            expand.grid(rep = 0:(NREP-1), f = FS, rule = "C_threatened", collapse = -0.90, Ne_anc = NES, prio = 2, stringsAsFactors = FALSE),
            expand.grid(rep = 0:(NREP-1), f = FS, rule = RULES, collapse = -0.99, Ne_anc = NES, prio = 3, stringsAsFactors = FALSE))
tk <- tk[!(tk$rule == "anchor" & tk$f == 0 & tk$collapse == -0.99), ]   # f = 0 is the same stable fit for both collapse levels
tk$id <- seq_len(nrow(tk))
cat(sprintf("Fits: %d on %d cores\n", nrow(tk), NCORE))

run_one <- function(i) { z <- tk[i, ]; sd0 <- 1e5*z$prio + i
  rl <- if (z$rule == "anchor") "A_random" else z$rule
  S_cl <- pick(rows_cl, z$f, rl, sd0); S_all <- pick(rows_all, z$f, rl, sd0 + 5e5)
  y_cl <- mix_pct(rows_cl, S_cl, z$Ne_anc, z$collapse, z$rep); y_all <- mix_pct(rows_all, S_all, z$Ne_anc, z$collapse, z$rep)
  fp <- fit_int(y_cl, se_cl^2, paper_cl, 7e5 + i)
  data.frame(z, f_real_clean = length(S_cl)/length(rows_cl), f_real_all = length(S_all)/length(rows_all),
             N_clean = fp["n"], pct_trim_clean = trim(y_cl), pct_trim_all = trim(y_all),
             pct_mcmc = fp["mean"], pct_mcmc_lo = fp["lo"], pct_mcmc_hi = fp["hi"], pct_mcmc_p = fp["pMCMC"], row.names = NULL) }
res <- list()
for (p in sort(unique(tk$prio))) { ii <- tk$id[tk$prio == p]
  out <- mclapply(ii, function(i) tryCatch(run_one(i), error = function(e) conditionMessage(e)), mc.cores = NCORE, mc.preschedule = FALSE)
  bad <- !vapply(out, is.data.frame, logical(1)); if (any(bad)) { cat("Failed fits:", sum(bad), "\n"); print(out[bad][1]) }
  res <- c(res, out[!bad]); pf <- do.call(rbind, res)
  write.csv(pf, file.path(NGL, "tmp/mixture_scenarios_v2_perfit.csv"), row.names = FALSE)
  cat(sprintf("priority %d done: %d fits, %.1f min\n", p, nrow(pf), as.numeric(difftime(Sys.time(), t0, units = "mins")))) }
pf <- do.call(rbind, res)

## per cell; anchors duplicated into every rule so curves run f = 0 .. 1 (rule C stops at its cap)
anc <- pf[pf$rule == "anchor", ]; anc0 <- anc[anc$f == 0, ]
anc_all <- do.call(rbind, lapply(RULES, function(r) do.call(rbind, lapply(COLLAPSE, function(c) {
  a <- rbind(transform(anc0, collapse = c), anc[anc$f == 1 & anc$collapse == c, ]); a$rule <- r; a }))))
anc_all <- anc_all[!(anc_all$rule == "C_threatened" & anc_all$f == 1), ]
pc <- rbind(pf[pf$rule != "anchor", ], anc_all)
cell <- pc %>% group_by(Ne_anc, collapse, rule, f) %>%
  summarise(n_fits = n(), f_real_clean = mean(f_real_clean), f_real_all = mean(f_real_all), N_clean = median(N_clean),
            pct_trim_clean_mean = mean(pct_trim_clean), pct_trim_clean_lo = quantile(pct_trim_clean, .025), pct_trim_clean_hi = quantile(pct_trim_clean, .975),
            pct_trim_all_mean = mean(pct_trim_all), pct_trim_all_lo = quantile(pct_trim_all, .025), pct_trim_all_hi = quantile(pct_trim_all, .975),
            pct_mcmc_mean = mean(pct_mcmc), pct_mcmc_lo = quantile(pct_mcmc, .025), pct_mcmc_hi = quantile(pct_mcmc, .975),
            frac_mcmc_sig_neg = mean(pct_mcmc_p < 0.05 & pct_mcmc < 0), frac_mcmc_le_ref = mean(pct_mcmc <= REF_PCT), .groups = "drop") %>%
  mutate(capped = rule == "C_threatened" & f_real_clean + 1e-9 < f & f > 0) %>% arrange(collapse, rule, Ne_anc, f)
write.csv(cell, file.path(NGL, "tmp/mixture_scenarios_v2.csv"), row.names = FALSE)

## f at which the mean recovered value first reaches -1.40% (linear interpolation in realised f, clean rows)
iso <- function(x, y, ref) { o <- order(x); x <- x[o]; y <- y[o]; if (y[1] <= ref) return(x[1])
  i <- which(y <= ref)[1]; if (is.na(i)) return(NA_real_); x[i-1] + (ref - y[i-1])*(x[i] - x[i-1])/(y[i] - y[i-1]) }
summ <- cell %>% group_by(Ne_anc, collapse, rule) %>%
  summarise(f_max_tested = max(f_real_clean), f_at_mcmc_m1.40 = iso(f_real_clean, pct_mcmc_mean, REF_PCT),
            f_at_trimclean_m1.40 = iso(f_real_clean, pct_trim_clean_mean, REF_PCT),
            f_at_trimall_m1.40 = iso(f_real_all, pct_trim_all_mean, REF_PCT),
            mcmc_at_f0.05 = pct_mcmc_mean[which.min(abs(f - 0.05))], mcmc_at_f0.10 = pct_mcmc_mean[which.min(abs(f - 0.10))],
            mcmc_at_fmax = pct_mcmc_mean[which.max(f_real_clean)], .groups = "drop") %>% arrange(collapse, rule, Ne_anc)
write.csv(summ, file.path(NGL, "tmp/mixture_scenarios_v2_summary.csv"), row.names = FALSE)
options(width = 200)
cat("\nPer cell (clean-row MCMC intercept %, 2.5-97.5% over 15 reps):\n")
print(as.data.frame(cell[, c("collapse","rule","Ne_anc","f","f_real_clean","pct_trim_clean_mean","pct_trim_all_mean","pct_mcmc_mean","pct_mcmc_lo","pct_mcmc_hi","frac_mcmc_le_ref")]), digits = 3)
cat("\nf at which the recovered value reaches -1.40% (NA = not reached within tested f):\n"); print(as.data.frame(summ), digits = 3)

## figure: recovered MCMC intercept vs f, one line per Ne, facets rule x collapse
theme_paper <- function() theme_minimal(base_family = "serif") +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.ticks = element_line(color = "grey"), legend.position = "right")
NE_COLS <- c("100" = "#08306b", "500" = "#2166ac", "2000" = "#4f9bd8", "10000" = "#9ecae1")
pl <- cell %>% filter(f <= 0.5) %>% mutate(collapse_lab = sprintf("%d%% collapse of f rows", round(-100*collapse)),
  rule_lab = c(A_random = "A: random rows", B_longest_interval = "B: most generations", C_threatened = "C: threatened (VU/EN/CR)")[rule])
p <- ggplot(pl, aes(100*f_real_clean, pct_mcmc_mean, color = factor(Ne_anc), fill = factor(Ne_anc))) +
  geom_hline(yintercept = REF_PCT, color = "red", linewidth = .5) + geom_hline(yintercept = 0, color = "navy", linetype = "dotted") +
  geom_ribbon(aes(ymin = pct_mcmc_lo, ymax = pct_mcmc_hi), alpha = .15, color = NA) + geom_line(linewidth = .7) + geom_point(size = 1.3) +
  facet_grid(collapse_lab ~ rule_lab, scales = "free_y") +
  scale_color_manual(values = NE_COLS, name = "Ancestral Ne") + scale_fill_manual(values = NE_COLS, guide = "none") +
  labs(x = "Rows collapsing, f (% of 901 clean pi/He rows); all other rows stable", y = "Recovered MCMCglmm % change (clean rows)",
       subtitle = "Red: observed MCMCglmm estimate, -1.40%. Ribbons: 2.5-97.5% over 15 replicate meta-analyses.") + theme_paper()
ggsave(file.path(NGL, "figs/mixture_scenarios_v2.pdf"), p, width = 10, height = 6)
ggsave(file.path(NGL, "figs/mixture_scenarios_v2.png"), p, width = 10, height = 6, dpi = 200)
cat(sprintf("\nRuntime: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
