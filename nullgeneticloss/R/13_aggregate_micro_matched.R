## 13_aggregate_micro_matched.R  (F4, 2026-10-24)
## Re-aggregation of the SMM sweep (sim_msprime_micro.py) with two fixes relative to 08:
##  (1) per-row Hedges' g uses Shaw's effect-size SDs (ES.Early.SD / ES.Recent.SD), which
##      reproduce Shaw's own HedgesG column; 08 used Early.Error/Recent.Error, which are
##      SE/CI/variance for part of the rows (Error.Type) and so put g on a different scale;
##  (2) the observed reference values are computed on EXACTLY the simulated rows with
##      EXACTLY the same estimators (inverse-variance g, trimmed arithmetic %), instead of
##      the MCMCglmm intercept of a different subset (-0.084 / -1.40%).
## Writes NEW files only (suffix _v2); 08 outputs are untouched.
## Run from nullgeneticloss/ root:  Rscript R/13_aggregate_micro_matched.R
suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(tidyr) })
NGL  <- "."
DATA <- file.path("..", "Supporting Data 3 (systematic review dataset)- Final Dataset.csv")
d <- read.csv(DATA, check.names = TRUE, stringsAsFactors = FALSE)
num <- function(x) suppressWarnings(as.numeric(x))
for (col in c("Early.Sample.N","Recent.Sample.N","N.Loci","Early.Diversity","Recent.Diversity",
              "Early.Error","Recent.Error","ES.Early.SD","ES.Recent.SD","HedgesG","HedgesG.err","Gen.interval"))
  d[[col]] <- num(d[[col]])

## ---- (a) what are the error columns? ----
cat("Error.Type (all rows):\n"); print(table(d$Error.Type, useNA = "ifany"))
G23 <- d %>% filter(Diversity.Type.Group %in% c("Group2","Group3"))
G23$ratio <- G23$ES.Early.SD / G23$Early.Error
cat("\nES.Early.SD / Early.Error by Error.Type (Group2+3):\n")
print(as.data.frame(G23 %>% group_by(Error.Type) %>%
  summarise(n = n(), med = median(ratio, na.rm=TRUE), q10 = quantile(ratio,.1,na.rm=TRUE),
            q90 = quantile(ratio,.9,na.rm=TRUE), n_ratio_ne1 = sum(abs(ratio-1) > 0.05, na.rm=TRUE))), digits=3)

## ---- (b) reproduce Shaw's g from ES SDs ----
compute_hedges <- function(M1, M2, SD1, SD2, N1, N2) {
  pooled <- pmax(sqrt(((N1-1)*SD1^2 + (N2-1)*SD2^2) / (N1+N2-2)), 1e-9)
  g <- (1 - 3/(4*(N1+N2) - 9)) * (M2 - M1) / pooled
  list(g = g, var = (N1+N2)/(N1*N2) + g^2/(2*(N1+N2-2)))
}
ok <- with(G23, is.finite(ES.Early.SD)&is.finite(ES.Recent.SD)&ES.Early.SD>0&ES.Recent.SD>0&is.finite(HedgesG))
rep_g <- compute_hedges(G23$Early.Diversity[ok], G23$Recent.Diversity[ok], G23$ES.Early.SD[ok], G23$ES.Recent.SD[ok],
                        G23$Early.Sample.N[ok], G23$Recent.Sample.N[ok])$g
cat(sprintf("\nReproduce Shaw HedgesG from ES.*.SD: n=%d cor=%.4f median|diff|=%.4f  (Early.Error-as-SD: cor=%.3f)\n",
            sum(ok), cor(rep_g, G23$HedgesG[ok]), median(abs(rep_g - G23$HedgesG[ok])),
            cor(compute_hedges(G23$Early.Diversity[ok], G23$Recent.Diversity[ok], G23$Early.Error[ok], G23$Recent.Error[ok],
                        G23$Early.Sample.N[ok], G23$Recent.Sample.N[ok])$g, G23$HedgesG[ok], use="complete.obs")))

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
cat(sprintf("\nLoaded %d sim rows from %d files.\n", nrow(sim), length(sim_files)))
simrows <- unique(sim$RowID)
shaw_meta <- d %>% select(RowID, PaperID, Binomen.rotl, Diversity.Type, Diversity.Type.Group, Marker.Type.Grouped, Error.Type,
                          Early.Sample.N, Recent.Sample.N, Early.Diversity, Recent.Diversity, SD_early, SD_recent, sd_imputed, HedgesG, HedgesG.err)
cat(sprintf("Simulated rows: %d; with ES SD imputed: %d; Error.Type not 'SD': %d\n", length(simrows),
            sum(shaw_meta$sd_imputed[shaw_meta$RowID %in% simrows]),
            sum(shaw_meta$Error.Type[shaw_meta$RowID %in% simrows] != "SD", na.rm=TRUE)))

m <- sim %>% filter(!is.na(He_early_sim), !is.na(He_recent_sim), He_early_sim > 1e-9) %>%
  inner_join(shaw_meta, by = "RowID") %>%
  mutate(sim_delta = (He_recent_sim - He_early_sim)/He_early_sim, synth_recent = Early.Diversity * (1 + sim_delta))
es <- compute_hedges(m$Early.Diversity, m$synth_recent, m$SD_early, m$SD_recent, m$Early.Sample.N, m$Recent.Sample.N)
m$g <- es$g; m$varg <- es$var; m$pct <- 100*m$sim_delta
m <- m[is.finite(m$g) & is.finite(m$varg) & m$varg > 0 & is.finite(m$pct) & abs(m$pct) < 1000, ]
agg <- m %>% group_by(Ne_anc, change_c, rep) %>%
  summarise(N = n(), g_weighted = sum(g/varg)/sum(1/varg), g_arith = mean(g),
            pct_trim = mean(pct[abs(pct) < 200]), pct_median = median(pct), .groups = "drop")

## ---- (d) matched observed reference: same rows, same estimators ----
o <- shaw_meta %>% filter(RowID %in% simrows)
eo <- compute_hedges(o$Early.Diversity, o$Recent.Diversity, o$SD_early, o$SD_recent, o$Early.Sample.N, o$Recent.Sample.N)
o$g <- eo$g; o$varg <- eo$var; o$pct <- 100*(o$Recent.Diversity - o$Early.Diversity)/o$Early.Diversity
o <- o[is.finite(o$g) & is.finite(o$varg) & o$varg > 0 & is.finite(o$pct) & abs(o$pct) < 1000, ]
okS <- is.finite(o$HedgesG) & is.finite(o$HedgesG.err) & o$HedgesG.err > 0
anch <- data.frame(
  quantity = c("g_weighted_obs","g_arith_obs","g_weighted_obs_ShawColumns","pct_trim_obs","pct_median_obs","N_rows","N_species","N_papers",
               "g_mcmc_clean_piHe_ARA_TextS2","pct_mcmc_clean_piHe_TextS2"),
  value = c(sum(o$g/o$varg)/sum(1/o$varg), mean(o$g), sum(o$HedgesG[okS]/o$HedgesG.err[okS]^2)/sum(1/o$HedgesG.err[okS]^2),
            mean(o$pct[abs(o$pct) < 200]), median(o$pct), nrow(o), n_distinct(o$Binomen.rotl), n_distinct(o$PaperID), -0.084, -1.40))
cat("\nMatched observed reference values (same rows, same estimators):\n"); print(anch, digits=4)
G_OBS <- anch$value[anch$quantity=="g_weighted_obs"]; P_OBS <- anch$value[anch$quantity=="pct_trim_obs"]

summ <- agg %>% group_by(Ne_anc, change_c) %>%
  summarise(n_reps = n(), g_w_mean = mean(g_weighted), g_w_p025 = quantile(g_weighted,.025), g_w_p975 = quantile(g_weighted,.975),
            g_arith_mean = mean(g_arith),
            pct_trim_mean = mean(pct_trim), pct_trim_p025 = quantile(pct_trim,.025), pct_trim_p975 = quantile(pct_trim,.975),
            p_below_g_matched = mean(g_weighted <= G_OBS), p_below_pct_matched = mean(pct_trim <= P_OBS),
            p_below_g_084 = mean(g_weighted <= -0.084), p_below_pct_140 = mean(pct_trim <= -1.40), .groups="drop") %>%
  arrange(Ne_anc, desc(change_c))
cat("\n--- Recovered effect by (Ne_anc, change_c), ES-SD scale ---\n"); print(as.data.frame(summ), digits=3)

## ---- (e) iso-lines: true decline at which the mean recovered g (or %) equals a reference ----
iso <- function(ne, y, ref){ s <- summ[summ$Ne_anc==ne,]; x <- -s$change_c*100; yy <- s[[y]]; o2 <- order(x); x<-x[o2]; yy<-yy[o2]
  if (all(yy > ref)) return(NA_real_); i <- which(yy <= ref)[1]; if (i==1) return(x[1]); x[i-1] + (ref-yy[i-1])*(x[i]-x[i-1])/(yy[i]-yy[i-1]) }
isol <- expand.grid(Ne_anc = sort(unique(summ$Ne_anc)), reference = c("g_matched_obs","g_minus0.084","pct_matched_obs","pct_minus1.40"), stringsAsFactors=FALSE)
isol$ref_value <- c(G_OBS, -0.084, P_OBS, -1.40)[match(isol$reference, c("g_matched_obs","g_minus0.084","pct_matched_obs","pct_minus1.40"))]
isol$decline_pct_at_ref <- mapply(function(ne, r, v) iso(ne, if (grepl("^g", r)) "g_w_mean" else "pct_trim_mean", v), isol$Ne_anc, isol$reference, isol$ref_value)
cat("\nIso-lines (true decline % whose mean recovered value equals the reference):\n"); print(isol, digits=3)

write.csv(agg,  file.path(NGL,"tmp/micro_meta_per_rep_v2.csv"), row.names = FALSE)
write.csv(summ, file.path(NGL,"tmp/micro_meta_summary_v2.csv"), row.names = FALSE)
write.csv(anch, file.path(NGL,"tmp/micro_anchors_matched_v2.csv"), row.names = FALSE)
write.csv(isol, file.path(NGL,"tmp/micro_isolines_v2.csv"), row.names = FALSE)

## ---- (f) figures v2: red = matched observed (same rows & estimator); grey dashed (% panel only) = MCMCglmm clean-subset value (Text S2).
## The g panel carries no -0.084 line (different estimator and subset; removed 2026-10-24 per decisions O2 Q7). ----
theme_paper <- function() theme_minimal(base_family = "serif") +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.ticks = element_line(color="grey"), legend.position = "right")
NE_COLS <- c("100"="#08306b","500"="#2166ac","2000"="#4f9bd8","10000"="#9ecae1")
summ$decline_pct <- -summ$change_c * 100
pA <- ggplot(summ, aes(x = decline_pct, y = pct_trim_mean, color = factor(Ne_anc), group = factor(Ne_anc))) +
  geom_hline(yintercept = P_OBS, color = "red", linewidth = .6) +
  geom_hline(yintercept = -1.40, color = "grey40", linetype = "dashed", linewidth = .5) +
  geom_hline(yintercept = 0, color = "navy", linetype = "dotted") +
  geom_ribbon(aes(ymin = pct_trim_p025, ymax = pct_trim_p975, fill = factor(Ne_anc)), alpha = .15, color = NA) +
  geom_line(linewidth = .8) + geom_point(size = 1.6) +
  scale_color_manual(values = NE_COLS, name = "Ancestral Ne") + scale_fill_manual(values = NE_COLS, guide = "none") +
  labs(x = "True population-size decline (%)  [negative = growth]", y = "Recovered meta-analytic % change (trimmed mean)",
       subtitle = sprintf("Red: observed, same %d rows & estimator = %+.2f%%.  Grey dashed: MCMCglmm clean pi/He subset = -1.40%%.", nrow(o), P_OBS)) + theme_paper()
ggsave(file.path(NGL,"figs/micro_pct_vs_change_v2.pdf"), pA, width = 8, height = 5.2)
ggsave(file.path(NGL,"figs/micro_pct_vs_change_v2.png"), pA, width = 8, height = 5.2, dpi = 200)
pB <- ggplot(summ, aes(x = decline_pct, y = g_w_mean, color = factor(Ne_anc), group = factor(Ne_anc))) +
  geom_hline(yintercept = G_OBS, color = "red", linewidth = .6) +
  geom_hline(yintercept = 0, color = "navy", linetype = "dotted") +
  geom_ribbon(aes(ymin = g_w_p025, ymax = g_w_p975, fill = factor(Ne_anc)), alpha = .15, color = NA) +
  geom_line(linewidth = .8) + geom_point(size = 1.6) +
  scale_color_manual(values = NE_COLS, name = "Ancestral Ne") + scale_fill_manual(values = NE_COLS, guide = "none") +
  labs(x = "True population-size decline (%)  [negative = growth]", y = "Recovered inverse-variance weighted Hedges' g",
       subtitle = sprintf("Red: observed, same %d rows & estimator = %.3f.", nrow(o), G_OBS)) + theme_paper()
ggsave(file.path(NGL,"figs/micro_g_vs_change_v2.pdf"), pB, width = 8, height = 5.2)
ggsave(file.path(NGL,"figs/micro_g_vs_change_v2.png"), pB, width = 8, height = 5.2, dpi = 200)
cat("\nDone: tmp/micro_meta_{per_rep,summary}_v2.csv, micro_anchors_matched_v2.csv, micro_isolines_v2.csv, figs/micro_{g,pct}_vs_change_v2.*\n")
