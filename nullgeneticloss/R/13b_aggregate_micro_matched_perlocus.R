## 13b_aggregate_micro_matched_perlocus.R  (A4, 2026-10-24)
## Copy of 13_aggregate_micro_matched.R with ONE substantive change (DECISIONS.md G2 / R2 blocker 2):
## the Hedges' g sample sizes are Shaw et al.'s PER-LOCUS sample sizes n1 = ES.Early.N, n2 = ES.Recent.N
## (fallback: N.Loci for both when ES.*.N is missing; rows documented below), not individuals
## (Early.Sample.N / Recent.Sample.N). ES.*.SD are SDs across loci, so these are the n that reproduce
## Shaw's HedgesG and HedgesG.err (= sampling VARIANCE v = (n1+n2)/(n1 n2) + g^2/(2(n1+n2-2))).
## Applied to the simulated rows AND to the same-row observed references. Everything else identical.
## Additions: reproduction check of HedgesG/HedgesG.err; Shaw-column weighted g with weights 1/HedgesG.err;
## iso-lines also interpolated on log(N0/N1); distinguishability (95% range overlap with stable) per Ne.
## Writes NEW files only (suffix _v3); the % figure is unchanged and not regenerated.
## Run from nullgeneticloss/ root:  Rscript R/13b_aggregate_micro_matched_perlocus.R
suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(tidyr) })
NGL  <- "."
DATA <- file.path("..", "Supporting Data 3 (systematic review dataset)- Final Dataset.csv")
d <- read.csv(DATA, check.names = TRUE, stringsAsFactors = FALSE)
num <- function(x) suppressWarnings(as.numeric(x))
for (col in c("Early.Sample.N","Recent.Sample.N","N.Loci","Early.Diversity","Recent.Diversity",
              "Early.Error","Recent.Error","ES.Early.SD","ES.Recent.SD","ES.Early.N","ES.Recent.N","HedgesG","HedgesG.err","Gen.interval"))
  d[[col]] <- num(d[[col]])

## ---- per-locus sample sizes (the only change vs 13_) ----
d <- d %>% mutate(fb_n = !(is.finite(ES.Early.N) & ES.Early.N > 0 & is.finite(ES.Recent.N) & ES.Recent.N > 0),
                  n1_pl = ifelse(fb_n, N.Loci, ES.Early.N), n2_pl = ifelse(fb_n, N.Loci, ES.Recent.N))

compute_hedges <- function(M1, M2, SD1, SD2, N1, N2) {
  pooled <- pmax(sqrt(((N1-1)*SD1^2 + (N2-1)*SD2^2) / (N1+N2-2)), 1e-9)
  g <- (1 - 3/(4*(N1+N2) - 9)) * (M2 - M1) / pooled
  list(g = g, var = (N1+N2)/(N1*N2) + g^2/(2*(N1+N2-2)))
}

## ---- (b) reproduce Shaw's g and variance (all rows with Shaw's own ES SDs) ----
ok <- with(d, is.finite(ES.Early.SD)&is.finite(ES.Recent.SD)&ES.Early.SD>0&ES.Recent.SD>0&is.finite(HedgesG)&is.finite(n1_pl)&is.finite(n2_pl)&(n1_pl+n2_pl)>2)
rp <- compute_hedges(d$Early.Diversity[ok], d$Recent.Diversity[ok], d$ES.Early.SD[ok], d$ES.Recent.SD[ok], d$n1_pl[ok], d$n2_pl[ok])
ri <- compute_hedges(d$Early.Diversity[ok], d$Recent.Diversity[ok], d$ES.Early.SD[ok], d$ES.Recent.SD[ok], d$Early.Sample.N[ok], d$Recent.Sample.N[ok])
okv <- is.finite(d$HedgesG.err[ok]) & d$HedgesG.err[ok] > 0
REPRO <- data.frame(set = "all rows with ES SDs", n = sum(ok),
  frac_g_within_0.01_perlocus = mean(abs(rp$g - d$HedgesG[ok]) < 0.01, na.rm=TRUE),
  frac_g_within_0.01_individuals = mean(abs(ri$g - d$HedgesG[ok]) < 0.01, na.rm=TRUE),
  cor_g_perlocus = cor(rp$g, d$HedgesG[ok], use="complete.obs"),
  frac_var_within_5pct_perlocus = mean(abs(rp$var[okv]/d$HedgesG.err[ok][okv] - 1) < 0.05, na.rm=TRUE),
  median_var_ratio_perlocus = median(rp$var[okv]/d$HedgesG.err[ok][okv], na.rm=TRUE),
  median_var_ratio_individuals = median(ri$var[okv]/d$HedgesG.err[ok][okv], na.rm=TRUE))
cat("\nReproduction of Shaw's HedgesG / HedgesG.err:\n"); print(REPRO, digits = 4)
cat(sprintf("Per-locus n fallback to N.Loci (ES.*.N missing/<=0): %d of %d rows overall\n", sum(d$fb_n), nrow(d)))

## ---- (c) SD table for the sweep (ES SDs; impute group median when missing) ----
imp <- d %>% filter(Diversity.Type.Group %in% c("Group1","Group2","Group3"), Early.Diversity > 0, Recent.Diversity > 0) %>%
  group_by(Diversity.Type.Group) %>%
  summarise(med_e = median(ES.Early.SD[ES.Early.SD > 0], na.rm=TRUE), med_r = median(ES.Recent.SD[ES.Recent.SD > 0], na.rm=TRUE), .groups="drop")
d <- d %>% left_join(imp, by="Diversity.Type.Group") %>%
  mutate(SD_early  = ifelse(is.na(ES.Early.SD)  | ES.Early.SD  <= 0, med_e, ES.Early.SD),
         SD_recent = ifelse(is.na(ES.Recent.SD) | ES.Recent.SD <= 0, med_r, ES.Recent.SD),
         sd_imputed = is.na(ES.Early.SD) | ES.Early.SD <= 0 | is.na(ES.Recent.SD) | ES.Recent.SD <= 0)

sim_files <- list.files(file.path(NGL,"tmp"), pattern = "^micro_sweep_Ne.*\\.csv$", full.names = TRUE)
stopifnot(length(sim_files) > 0)
sim <- do.call(rbind, lapply(sim_files, read.csv, stringsAsFactors = FALSE))
sim <- sim[, c("RowID","Ne_anc","change_c","rep","He_early_sim","He_recent_sim")]
cat(sprintf("\nLoaded %d sim rows from %d files.\n", nrow(sim), length(sim_files)))
simrows <- unique(sim$RowID)
shaw_meta <- d %>% select(RowID, PaperID, Binomen.rotl, Diversity.Type, Diversity.Type.Group, Marker.Type.Grouped, Error.Type,
                          n1_pl, n2_pl, fb_n, Early.Diversity, Recent.Diversity, SD_early, SD_recent, sd_imputed, HedgesG, HedgesG.err)
sm <- shaw_meta[shaw_meta$RowID %in% simrows, ]
FB <- c(sim_rows = nrow(sm), fallback_NLoci = sum(sm$fb_n), still_missing_n = sum(!is.finite(sm$n1_pl) | !is.finite(sm$n2_pl)),
        n_le_1 = sum(sm$n1_pl + sm$n2_pl <= 2, na.rm=TRUE), sd_imputed = sum(sm$sd_imputed))
cat("Simulated rows: per-locus n fallback / missing counts:\n"); print(FB)

m <- sim %>% filter(!is.na(He_early_sim), !is.na(He_recent_sim), He_early_sim > 1e-9) %>%
  inner_join(shaw_meta, by = "RowID") %>%
  mutate(sim_delta = (He_recent_sim - He_early_sim)/He_early_sim, synth_recent = Early.Diversity * (1 + sim_delta))
es <- compute_hedges(m$Early.Diversity, m$synth_recent, m$SD_early, m$SD_recent, m$n1_pl, m$n2_pl)
m$g <- es$g; m$varg <- es$var; m$pct <- 100*m$sim_delta
m <- m[is.finite(m$g) & is.finite(m$varg) & m$varg > 0 & is.finite(m$pct) & abs(m$pct) < 1000, ]
agg <- m %>% group_by(Ne_anc, change_c, rep) %>%
  summarise(N = n(), g_weighted = sum(g/varg)/sum(1/varg), g_arith = mean(g),
            pct_trim = mean(pct[abs(pct) < 200]), pct_median = median(pct), .groups = "drop")

## ---- (d) matched observed reference: same rows, same estimators ----
o <- shaw_meta %>% filter(RowID %in% simrows)
eo <- compute_hedges(o$Early.Diversity, o$Recent.Diversity, o$SD_early, o$SD_recent, o$n1_pl, o$n2_pl)
o$g <- eo$g; o$varg <- eo$var; o$pct <- 100*(o$Recent.Diversity - o$Early.Diversity)/o$Early.Diversity
o <- o[is.finite(o$g) & is.finite(o$varg) & o$varg > 0 & is.finite(o$pct) & abs(o$pct) < 1000, ]
okS <- is.finite(o$HedgesG) & is.finite(o$HedgesG.err) & o$HedgesG.err > 0
okR <- okS & !o$sd_imputed
cat(sprintf("\nSame-row reproduction: frac |g - HedgesG| < 0.01 = %.4f (n=%d, incl. %d imputed-SD rows); non-imputed rows only: %.4f (n=%d); var within 5%% of HedgesG.err (non-imputed): %.4f\n",
            mean(abs(o$g[okS] - o$HedgesG[okS]) < 0.01), sum(okS), sum(okS & o$sd_imputed),
            mean(abs(o$g[okR] - o$HedgesG[okR]) < 0.01), sum(okR), mean(abs(o$varg[okR]/o$HedgesG.err[okR] - 1) < 0.05)))
REPRO <- rbind(REPRO, data.frame(set = "simulated rows (same-row observed)", n = sum(okS),
  frac_g_within_0.01_perlocus = mean(abs(o$g[okS] - o$HedgesG[okS]) < 0.01), frac_g_within_0.01_individuals = NA,
  cor_g_perlocus = cor(o$g[okS], o$HedgesG[okS]), frac_var_within_5pct_perlocus = mean(abs(o$varg[okS]/o$HedgesG.err[okS] - 1) < 0.05),
  median_var_ratio_perlocus = median(o$varg[okS]/o$HedgesG.err[okS]), median_var_ratio_individuals = NA),
  data.frame(set = "simulated rows, Shaw SDs not imputed", n = sum(okR),
  frac_g_within_0.01_perlocus = mean(abs(o$g[okR] - o$HedgesG[okR]) < 0.01), frac_g_within_0.01_individuals = NA,
  cor_g_perlocus = cor(o$g[okR], o$HedgesG[okR]), frac_var_within_5pct_perlocus = mean(abs(o$varg[okR]/o$HedgesG.err[okR] - 1) < 0.05),
  median_var_ratio_perlocus = median(o$varg[okR]/o$HedgesG.err[okR]), median_var_ratio_individuals = NA))
anch <- data.frame(
  quantity = c("g_weighted_obs","g_arith_obs","g_weighted_obs_ShawColumns_w1overErr","g_weighted_obs_ShawColumns_w1overErr2_OLD",
               "pct_trim_obs","pct_median_obs","N_rows","N_species","N_papers","N_rows_ShawColumns",
               "g_mcmc_clean_piHe_ARA_TextS2","pct_mcmc_clean_piHe_TextS2"),
  value = c(sum(o$g/o$varg)/sum(1/o$varg), mean(o$g),
            sum(o$HedgesG[okS]/o$HedgesG.err[okS])/sum(1/o$HedgesG.err[okS]),
            sum(o$HedgesG[okS]/o$HedgesG.err[okS]^2)/sum(1/o$HedgesG.err[okS]^2),
            mean(o$pct[abs(o$pct) < 200]), median(o$pct), nrow(o), n_distinct(o$Binomen.rotl), n_distinct(o$PaperID), sum(okS), -0.084, -1.40))
cat("\nMatched observed reference values (same rows, same estimators, per-locus n):\n"); print(anch, digits=4)
G_OBS <- anch$value[anch$quantity=="g_weighted_obs"]; P_OBS <- anch$value[anch$quantity=="pct_trim_obs"]

summ <- agg %>% group_by(Ne_anc, change_c) %>%
  summarise(n_reps = n(), g_w_mean = mean(g_weighted), g_w_p025 = quantile(g_weighted,.025), g_w_p975 = quantile(g_weighted,.975),
            g_arith_mean = mean(g_arith),
            pct_trim_mean = mean(pct_trim), pct_trim_p025 = quantile(pct_trim,.025), pct_trim_p975 = quantile(pct_trim,.975),
            p_below_g_matched = mean(g_weighted <= G_OBS), p_below_pct_matched = mean(pct_trim <= P_OBS),
            p_below_g_084 = mean(g_weighted <= -0.084), p_below_pct_140 = mean(pct_trim <= -1.40), .groups="drop") %>%
  arrange(Ne_anc, desc(change_c))
cat("\n--- Recovered effect by (Ne_anc, change_c), ES-SD scale, per-locus n ---\n"); print(as.data.frame(summ), digits=3)

## ---- (e) iso-lines: linear in decline %, and linear in log(N0/N1) = -log(1 + change_c) ----
iso_x <- function(x, yy, ref){ o2 <- order(x); x<-x[o2]; yy<-yy[o2]
  if (all(yy > ref)) return(NA_real_); i <- which(yy <= ref)[1]; if (i==1) return(x[1]); x[i-1] + (ref-yy[i-1])*(x[i]-x[i-1])/(yy[i]-yy[i-1]) }
iso <- function(ne, y, ref){ s <- summ[summ$Ne_anc==ne,]; iso_x(-s$change_c*100, s[[y]], ref) }
iso_log <- function(ne, y, ref){ s <- summ[summ$Ne_anc==ne,]; L <- iso_x(-log(1 + s$change_c), s[[y]], ref); 100*(1 - exp(-L)) }
bracket <- function(ne, y, ref){ s <- summ[summ$Ne_anc==ne,]; x <- -s$change_c*100; yy <- s[[y]]; o2 <- order(x); x<-x[o2]; yy<-yy[o2]
  i <- which(yy <= ref)[1]; if (is.na(i)) return(sprintf("> %g", max(x))); if (i==1) return(sprintf("<= %g", x[1])); sprintf("%g-%g", x[i-1], x[i]) }
REFS <- c(g_matched_obs = G_OBS, g_ShawColumns_w1overErr = anch$value[3], g_minus0.05 = -0.05, g_minus0.058 = -0.058, g_minus0.084 = -0.084,
          pct_matched_obs = P_OBS, pct_minus1.40 = -1.40)
isol <- expand.grid(Ne_anc = sort(unique(summ$Ne_anc)), reference = names(REFS), stringsAsFactors=FALSE)
isol$ref_value <- REFS[isol$reference]
ycol <- function(r) if (grepl("^g", r)) "g_w_mean" else "pct_trim_mean"
isol$decline_pct_at_ref <- mapply(function(ne, r, v) iso(ne, ycol(r), v), isol$Ne_anc, isol$reference, isol$ref_value)
isol$decline_pct_at_ref_logN <- mapply(function(ne, r, v) iso_log(ne, ycol(r), v), isol$Ne_anc, isol$reference, isol$ref_value)
isol$grid_bracket <- mapply(function(ne, r, v) bracket(ne, ycol(r), v), isol$Ne_anc, isol$reference, isol$ref_value)
isol$statement <- ifelse(is.na(isol$decline_pct_at_ref), "> 99% (not reached on the grid)", ifelse(isol$grid_bracket == "90-99", sprintf(">= %.0f%%", floor(pmin(isol$decline_pct_at_ref, isol$decline_pct_at_ref_logN))),
                         sprintf("%.0f%% (log-N: %.0f%%)", isol$decline_pct_at_ref, isol$decline_pct_at_ref_logN)))
cat("\nIso-lines (true decline % whose mean recovered value equals the reference):\n"); print(isol, digits=3)

## ---- (f) distinguishability: decline cells whose 95% range (over reps) overlaps the stable 95% range, per Ne ----
st <- summ %>% filter(change_c == 0) %>% select(Ne_anc, st_g_lo = g_w_p025, st_g_hi = g_w_p975, st_p_lo = pct_trim_p025, st_p_hi = pct_trim_p975)
dist <- summ %>% filter(change_c < 0) %>% left_join(st, by = "Ne_anc") %>%
  mutate(decline_pct = -100*change_c, g_overlaps_stable = g_w_p975 >= st_g_lo & g_w_p025 <= st_g_hi,
         pct_overlaps_stable = pct_trim_p975 >= st_p_lo & pct_trim_p025 <= st_p_hi) %>%
  select(Ne_anc, decline_pct, g_w_mean, g_w_p025, g_w_p975, st_g_lo, st_g_hi, g_overlaps_stable, pct_trim_p025, pct_trim_p975, st_p_lo, st_p_hi, pct_overlaps_stable)
cat("\nDistinguishability (95% range overlap with the stable 95% range):\n"); print(as.data.frame(dist), digits = 3)
cat("\nLargest overlapping decline per Ne (g scale):\n"); print(as.data.frame(dist %>% group_by(Ne_anc) %>%
  summarise(max_decline_overlap_g = suppressWarnings(max(decline_pct[g_overlaps_stable])), max_decline_overlap_pct = suppressWarnings(max(decline_pct[pct_overlaps_stable])))))
cat(sprintf("\nStable g (weighted) 95%% range pooled over Ne: %.4f to %.4f; per-Ne p025/p975 range: %.4f to %.4f\n",
  quantile(agg$g_weighted[agg$change_c==0], .025), quantile(agg$g_weighted[agg$change_c==0], .975), min(st$st_g_lo), max(st$st_g_hi)))

write.csv(agg,  file.path(NGL,"tmp/micro_meta_per_rep_v3.csv"), row.names = FALSE)
write.csv(summ, file.path(NGL,"tmp/micro_meta_summary_v3.csv"), row.names = FALSE)
write.csv(anch, file.path(NGL,"tmp/micro_anchors_matched_v3.csv"), row.names = FALSE)
write.csv(isol, file.path(NGL,"tmp/micro_isolines_v3.csv"), row.names = FALSE)
write.csv(dist, file.path(NGL,"tmp/micro_distinguishability_v3.csv"), row.names = FALSE)
write.csv(REPRO, file.path(NGL,"tmp/micro_reproduction_check_v3.csv"), row.names = FALSE)

## ---- (g) g figure v3 only (the % figure does not depend on n and is not regenerated) ----
theme_paper <- function() theme_minimal(base_family = "serif") +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.ticks = element_line(color="grey"), legend.position = "right")
NE_COLS <- c("100"="#08306b","500"="#2166ac","2000"="#4f9bd8","10000"="#9ecae1")
summ$decline_pct <- -summ$change_c * 100
pB <- ggplot(summ, aes(x = decline_pct, y = g_w_mean, color = factor(Ne_anc), group = factor(Ne_anc))) +
  geom_hline(yintercept = G_OBS, color = "red", linewidth = .6) +
  geom_hline(yintercept = 0, color = "navy", linetype = "dotted") +
  geom_ribbon(aes(ymin = g_w_p025, ymax = g_w_p975, fill = factor(Ne_anc)), alpha = .15, color = NA) +
  geom_line(linewidth = .8) + geom_point(size = 1.6) +
  scale_color_manual(values = NE_COLS, name = "Ancestral Ne") + scale_fill_manual(values = NE_COLS, guide = "none") +
  labs(x = "True population-size decline (%)  [negative = growth]", y = "Recovered inverse-variance weighted Hedges' g",
       subtitle = sprintf("Per-locus n (Shaw's ES.*.N). Red: observed, same %d rows & estimator = %.3f.", nrow(o), G_OBS)) + theme_paper()
ggsave(file.path(NGL,"figs/micro_g_vs_change_v3.pdf"), pB, width = 8, height = 5.2)
ggsave(file.path(NGL,"figs/micro_g_vs_change_v3.png"), pB, width = 8, height = 5.2, dpi = 200)
cat("\nDone: tmp/micro_meta_{per_rep,summary}_v3.csv, micro_anchors_matched_v3.csv, micro_isolines_v3.csv, micro_distinguishability_v3.csv, micro_reproduction_check_v3.csv, figs/micro_g_vs_change_v3.*\n")
