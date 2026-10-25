## 11_smm_perrow_null_tails.R
## Design-matched per-row SAMPLING null for He rows (microsatellite stepwise-mutation
## model, one noisy realization per draw; sim_msprime_micro.py, stable cells c=0),
## and a bidirectional tail recount of the observed % diversity changes used in
## main-text Fig. 1C,D and in the supplement ("BIOLOGICAL SAMPLING -- null scenario").
##
## Inputs (relative to nullgeneticloss/):
##   tmp/micro_sweep_Ne{100,500,2000,10000}.csv      stable cells (change_c==0), 15 reps/row/Ne
##   tmp/micro_stable_Ne{..}_reps60.csv (optional)   extra stable-only draws, 60 reps/row/Ne
##   ../tmp/dfpici.csv   clean pi/He observation table (Response-GlobalMetaAnalysisGenetics.Rmd)
##   ../tmp/ms.rda       the sequence-coalescent-grid null used for the current Fig. 1C,D (306 obs)
##   ../Supporting Data 3 (systematic review dataset)- Final Dataset.csv
## Outputs:
##   tmp/smm_perrow_null_quantiles.csv  per RowID: q01,q05,q50,q95,q99,sd,iqr,n draws (pooled over Ne) + per-Ne q05/q95
##   tmp/smm_tail_summary.csv           tail counts per observation set and null
##   tmp/smm_tail_species.csv           observations/species beyond the 5%/95% tails (both tails)
##   tmp/smm_tail_by_generation.csv     exceedance by generation-interval stratum
##   tmp/smm_pooled_stable_null.csv     pooled meta-analytic stable null (g, % change) per realization
##   ../figs/null_scenario_SMM.{pdf,png}        replacement for Fig. 1C,D panels (SMM null)
##   ../figs/null_scenario_SMM_strata.{pdf,png} exceedance by generation stratum, both tails
## Run from nullgeneticloss/ root:  Rscript R/11_smm_perrow_null_tails.R

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(cowplot); library(ggrepel)
})
set.seed(1)
DATA <- file.path("..", "Supporting Data 3 (systematic review dataset)- Final Dataset.csv")
has_showtext <- requireNamespace("showtext", quietly = TRUE) &&
  file.exists("/System/Library/Fonts/Supplemental/Times New Roman.ttf")
if (has_showtext) {
  showtext::showtext_auto()
  sysfonts::font_add("Times New Roman", regular = "/System/Library/Fonts/Supplemental/Times New Roman.ttf",
                     italic = "/System/Library/Fonts/Supplemental/Times New Roman Italic.ttf")
  FAM <- "Times New Roman"
} else FAM <- "serif"

## ---------------------------------------------------------------- observed data
d <- read.csv(DATA, check.names = TRUE, stringsAsFactors = FALSE)
d$observation <- seq_len(nrow(d))              # same index as the supplement Rmd (d$observation <- 1:nrow(d))
for (col in c("Early.Sample.N","Recent.Sample.N","N.Loci","Early.Diversity","Recent.Diversity",
              "Early.Error","Recent.Error","Gen.interval"))
  d[[col]] <- suppressWarnings(as.numeric(d[[col]]))
d$RowID <- as.character(d$RowID)

dfpici <- read.csv(file.path("..","tmp","dfpici.csv"), check.names = TRUE, stringsAsFactors = FALSE)
obs <- dfpici %>%
  select(observation, Percent.Change, SE.Percent.Change, pvalue, pvalue_color, Binomen.rotl, PaperID,
         n0, n1, N.Loci, Gen.interval, Interval) %>%
  left_join(d %>% select(observation, RowID, Diversity.Type, Marker.Type.Grouped, Red.List.status,
                         Early.Diversity, Recent.Diversity, Early.Sample.N, Recent.Sample.N,
                         Early.Error, Recent.Error, Error.Type, Binomen.rotl, PaperID),
            by = "observation", suffix = c("", ".d"))
stopifnot(all(obs$Binomen.rotl == obs$Binomen.rotl.d), all(obs$PaperID == obs$PaperID.d))
obs <- obs %>% select(-Binomen.rotl.d, -PaperID.d)

load(file.path("..","tmp","ms.rda"))              # object `ms`: coalescent-grid null, 306 observations
fig1_obs <- unique(ms$observation)
cg <- ms %>% group_by(observation) %>%
  summarise(q05_cg = quantile(relative_change, .05, na.rm = TRUE),
            q95_cg = quantile(relative_change, .95, na.rm = TRUE),
            iqr_cg = IQR(relative_change, na.rm = TRUE), n_cg = sum(is.finite(relative_change)), .groups = "drop")

## ---------------------------------------------------------------- SMM stable draws
sweep_files <- list.files("tmp", pattern = "^micro_sweep_Ne[0-9]+[.]csv$", full.names = TRUE)
extra_files <- list.files("tmp", pattern = "^micro_stable_Ne[0-9]+_reps60[.]csv$", full.names = TRUE)
## use an extra file only if its run finished (log ends with "Wrote")
extra_ok <- extra_files[sapply(extra_files, function(f) {
  lg <- sub("^tmp/micro_stable_(Ne[0-9]+_reps60)[.]csv$", "tmp/log_micro_stable_\\1.txt", f)
  file.exists(lg) && any(grepl("^Wrote", readLines(lg, warn = FALSE)))
})]
read_stable <- function(f) {
  x <- read.csv(f, stringsAsFactors = FALSE)
  x <- x[x$change_c == 0, c("RowID","Ne_anc","rep","He_early_sim","He_recent_sim","pct_change_sim")]
  x$source <- basename(f); x
}
sim <- do.call(rbind, lapply(c(sweep_files, extra_ok), read_stable))
sim$RowID <- as.character(sim$RowID)
sim <- sim[is.finite(sim$pct_change_sim), ]
cat(sprintf("Stable draws: %d from %d files (%s); rows %d; median draws/row %.0f\n",
            nrow(sim), length(c(sweep_files, extra_ok)), paste(basename(c(sweep_files, extra_ok)), collapse = ", "),
            length(unique(sim$RowID)), median(table(sim$RowID))))

qpool <- sim %>% group_by(RowID) %>%
  summarise(q01 = quantile(pct_change_sim, .01), q025 = quantile(pct_change_sim, .025), q05 = quantile(pct_change_sim, .05),
            q50 = median(pct_change_sim), q95 = quantile(pct_change_sim, .95), q975 = quantile(pct_change_sim, .975), q99 = quantile(pct_change_sim, .99),
            halfwidth95 = (quantile(pct_change_sim, .975) - quantile(pct_change_sim, .025)) / 2,
            sd_null = sd(pct_change_sim), iqr_null = IQR(pct_change_sim), n_draws = n(), .groups = "drop")
qne <- sim %>% group_by(RowID, Ne_anc) %>%
  summarise(q05 = quantile(pct_change_sim, .05), q95 = quantile(pct_change_sim, .95), .groups = "drop") %>%
  pivot_wider(names_from = Ne_anc, values_from = c(q05, q95), names_glue = "{.value}_Ne{Ne_anc}")
qall <- qpool %>% left_join(qne, by = "RowID")
write.csv(qall, "tmp/smm_perrow_null_quantiles.csv", row.names = FALSE)

## ---------------------------------------------------------------- join and define sets
x <- obs %>% inner_join(qpool, by = "RowID") %>% left_join(cg, by = "observation") %>%
  filter(is.finite(Percent.Change)) %>%
  mutate(lo = Percent.Change < q05, hi = Percent.Change > q95,
         lo1 = Percent.Change < q01, hi1 = Percent.Change > q99,
         lo_cg = Percent.Change < q05_cg, hi_cg = Percent.Change > q95_cg,
         genbin = cut(Gen.interval, c(-Inf, 1, 2, 5, 10, Inf), labels = c("<=1","1-2","2-5","5-10",">10")),
         fig1set = observation %in% fig1_obs)
cat(sprintf("dfpici rows %d; with SMM null %d (He %d, pi %d); Fig.1C,D set covered %d/%d\n",
            nrow(obs), nrow(x), sum(x$Diversity.Type == "He"), sum(x$Diversity.Type == "pi"),
            sum(x$fig1set), length(fig1_obs)))

## per-Ne sensitivity of the per-row 5% quantile
sens <- qne %>% filter(RowID %in% x$RowID)
cat("\nPer-Ne sensitivity of per-row q05 (dfpici rows): medians\n")
print(round(apply(sens[, grep("^q05_", names(sens))], 2, median, na.rm = TRUE), 2))
cat("Pairwise correlations of per-row q05 across Ne:\n")
print(round(cor(sens[, grep("^q05_", names(sens))], use = "pairwise"), 2))

## ---------------------------------------------------------------- tail recount
tail_summary <- function(z, set, null = c("SMM","CG")) {
  null <- match.arg(null)
  if (null == "SMM") { lo <- z$lo; hi <- z$hi; qlo <- z$q05; qhi <- z$q95 } else { lo <- z$lo_cg; hi <- z$hi_cg; qlo <- z$q05_cg; qhi <- z$q95_cg }
  keep <- !is.na(lo) & !is.na(hi); z <- z[keep, ]; lo <- lo[keep]; hi <- hi[keep]; qlo <- qlo[keep]; qhi <- qhi[keep]
  bt <- if (sum(lo) + sum(hi) > 0) binom.test(sum(lo), sum(lo) + sum(hi))$p.value else NA
  data.frame(set = set, null = null, n_obs = nrow(z), n_species = length(unique(z$Binomen.rotl)),
             lower_obs = sum(lo), lower_pct = 100 * mean(lo), lower_species = length(unique(z$Binomen.rotl[lo])),
             lower_mean_obs = mean(z$Percent.Change[lo]), lower_mean_null = mean(qlo[lo]),
             lower_excess = mean((z$Percent.Change - qlo)[lo]),
             upper_obs = sum(hi), upper_pct = 100 * mean(hi), upper_species = length(unique(z$Binomen.rotl[hi])),
             upper_mean_obs = mean(z$Percent.Change[hi]), upper_mean_null = mean(qhi[hi]),
             upper_excess = mean((z$Percent.Change - qhi)[hi]),
             binom_p_lower_vs_upper = bt,
             lower_1pct_obs = if (null == "SMM") sum(z$lo1) else NA, upper_1pct_obs = if (null == "SMM") sum(z$hi1) else NA,
             lower_sig_bonf = sum(lo & z$pvalue_color == -1), upper_sig_bonf = sum(hi & z$pvalue_color == 1),
             kakapo_in_lower = any(grepl("Strigops", z$Binomen.rotl[lo])),
             median_null_iqr = median(if (null == "SMM") z$iqr_null else z$iqr_cg, na.rm = TRUE),
             obs_iqr = IQR(z$Percent.Change), obs_sd = sd(z$Percent.Change),
             stringsAsFactors = FALSE)
}
sets <- list(
  "Fig1CD_306"      = x %>% filter(fig1set),
  "He_all"          = x %>% filter(Diversity.Type == "He"),
  "He_microsat"     = x %>% filter(Diversity.Type == "He", Marker.Type.Grouped == "Microsatellite"),
  "He_SEsubset_lt5" = x %>% filter(Diversity.Type == "He", SE.Percent.Change < 5),
  "He_gen_le1"      = x %>% filter(Diversity.Type == "He", Gen.interval <= 1),
  "He_gen_gt1"      = x %>% filter(Diversity.Type == "He", Gen.interval > 1))
ts <- bind_rows(lapply(names(sets), function(s) tail_summary(sets[[s]], s, "SMM")),
                tail_summary(sets[["Fig1CD_306"]], "Fig1CD_306", "CG"))
write.csv(ts, "tmp/smm_tail_summary.csv", row.names = FALSE)
cat("\n--- Tail recount ---\n"); print(as.data.frame(ts %>% mutate(across(where(is.numeric), ~ round(.x, 2)))))

## by generation stratum (He rows)
he <- x %>% filter(Diversity.Type == "He")
bygen <- he %>% group_by(genbin) %>%
  summarise(n = n(), lower_pct = 100 * mean(lo), upper_pct = 100 * mean(hi), lower_obs = sum(lo), upper_obs = sum(hi),
            ratio_lower_upper = sum(lo) / pmax(sum(hi), 1),
            binom_p = binom.test(sum(lo), sum(lo) + sum(hi))$p.value,
            mean_pct = mean(Percent.Change), median_pct = median(Percent.Change),
            obs_iqr = IQR(Percent.Change), null_iqr_median = median(iqr_null), .groups = "drop")
write.csv(bygen, "tmp/smm_tail_by_generation.csv", row.names = FALSE)
cat("\n--- Exceedance by generation-interval stratum (He rows, SMM null) ---\n")
print(as.data.frame(bygen %>% mutate(across(where(is.numeric), ~ round(.x, 3)))))

cat("\n--- Per-study Bonferroni significance vs SMM tails (He rows) ---\n")
print(table(tail = ifelse(he$lo, "lower", ifelse(he$hi, "upper", "within")), sig = he$pvalue_color))
cat(sprintf("\nReported SE of %% change (median) %.2f vs SMM sampling-null SD (median) %.2f; observed IQR/null IQR = %.2f\n",
            median(he$SE.Percent.Change, na.rm = TRUE), median(he$sd_null), IQR(he$Percent.Change) / median(he$iqr_null)))
cat(sprintf("Per-row 95%% sampling half-width (He rows): median %.1f%%, IQR %.1f-%.1f%%; share of rows with half-width > 17%%: %.1f%%; > 10%%: %.1f%%; > 5%%: %.1f%%\n",
            median(he$halfwidth95), quantile(he$halfwidth95, .25), quantile(he$halfwidth95, .75),
            100 * mean(he$halfwidth95 > 17), 100 * mean(he$halfwidth95 > 10), 100 * mean(he$halfwidth95 > 5)))
cat(sprintf("Same for the 306-row Fig.1C,D set: median half-width %.1f%%; coalescent-grid median half-width %.1f%%\n",
            median(he$halfwidth95[he$fig1set]),
            median((ms %>% group_by(observation) %>% summarise(h = (quantile(relative_change, .975, na.rm = TRUE) - quantile(relative_change, .025, na.rm = TRUE)) / 2, .groups = "drop"))$h)))

## species tables
sp <- x %>% filter(Diversity.Type == "He", lo | hi) %>%
  transmute(observation, RowID, PaperID, Binomen.rotl, Red.List.status, Marker.Type.Grouped, Gen.interval,
            Early.Sample.N, Recent.Sample.N, N.Loci, Early.Diversity, Recent.Diversity, Percent.Change,
            null_q05 = q05, null_q95 = q95, n_draws, tail = ifelse(lo, "decline_beyond_null", "increase_beyond_null"),
            excess = ifelse(lo, Percent.Change - q05, Percent.Change - q95),
            bonferroni_significant = pvalue_color != 0, in_Fig1CD_306 = fig1set,
            beyond_coalescent_grid_null = ifelse(is.na(lo_cg), NA, lo_cg | hi_cg)) %>%
  arrange(tail, Percent.Change)
write.csv(sp, "tmp/smm_tail_species.csv", row.names = FALSE)
cat(sprintf("\nSpecies beyond null (He rows): %d declining (%d obs), %d increasing (%d obs); %d species in both tails\n",
            length(unique(sp$Binomen.rotl[sp$tail == "decline_beyond_null"])), sum(sp$tail == "decline_beyond_null"),
            length(unique(sp$Binomen.rotl[sp$tail == "increase_beyond_null"])), sum(sp$tail == "increase_beyond_null"),
            length(intersect(sp$Binomen.rotl[sp$tail == "decline_beyond_null"], sp$Binomen.rotl[sp$tail == "increase_beyond_null"]))))
kk <- x[grepl("Strigops", x$Binomen.rotl), c("Binomen.rotl","Percent.Change","q05","q95","q05_cg","q95_cg","pvalue_color","Gen.interval")]
cat("Kakapo:\n"); print(as.data.frame(kk))

## ---------------------------------------------------------------- B3: pooled meta-analytic stable null
## SUPERSEDED by 13_aggregate_micro_matched.R: this pooled-g block used Early.Error as the SD, which is an SE or CI for 720 of 2,301 rows;
## its Hedges' g outputs (e.g. smm_pooled_stable_null.csv) are not cited. Percent-scale outputs unaffected.
## Same pooling as 08_aggregate_micro.R: synthetic recent value = Early.Diversity*(1+sim_delta),
## Hedges' g with the data's SDs (imputed where missing) and Ns, inverse-variance pooled; trimmed arithmetic %.
imp <- d %>% filter(Diversity.Type.Group %in% c("Group1","Group2","Group3"), Early.Diversity > 0, Recent.Diversity > 0) %>%
  group_by(Diversity.Type.Group) %>%
  summarise(med_e = median(Early.Error[Early.Error > 0], na.rm = TRUE), med_r = median(Recent.Error[Recent.Error > 0], na.rm = TRUE), .groups = "drop")
dd <- d %>% left_join(imp, by = "Diversity.Type.Group") %>%
  mutate(SD_early = ifelse(is.na(Early.Error) | Early.Error <= 0, med_e, Early.Error),
         SD_recent = ifelse(is.na(Recent.Error) | Recent.Error <= 0, med_r, Recent.Error)) %>%
  select(RowID, Early.Sample.N, Recent.Sample.N, Early.Diversity, SD_early, SD_recent)
compute_hedges <- function(M1, M2, SD1, SD2, N1, N2) {
  pooled <- pmax(sqrt(((N1-1)*SD1^2 + (N2-1)*SD2^2) / (N1+N2-2)), 1e-9)
  J <- 1 - 3/(4*(N1+N2) - 9); g <- J * (M2 - M1) / pooled
  list(g = g, var = (N1+N2)/(N1*N2) + g^2/(2*(N1+N2-2)))
}
m <- sim %>% filter(He_early_sim > 1e-9) %>% inner_join(dd, by = "RowID") %>%
  mutate(sim_delta = (He_recent_sim - He_early_sim) / He_early_sim, synth_recent = Early.Diversity * (1 + sim_delta),
         realization = paste(source, Ne_anc, rep))
es <- compute_hedges(m$Early.Diversity, m$synth_recent, m$SD_early, m$SD_recent, m$Early.Sample.N, m$Recent.Sample.N)
m$g <- es$g; m$varg <- es$var; m$pct <- 100 * m$sim_delta
m <- m[is.finite(m$g) & is.finite(m$varg) & m$varg > 0 & is.finite(m$pct) & abs(m$pct) < 1000, ]
pooled <- m %>% group_by(source, Ne_anc, rep) %>%
  summarise(N = n(), g_weighted = sum(g/varg)/sum(1/varg), g_arith = mean(g),
            pct_trim = mean(pct[abs(pct) < 200]), pct_median = median(pct), .groups = "drop")
## same, restricted to the clean pi/He rows (dfpici): the set the main text pools
pooled_clean <- m %>% filter(RowID %in% x$RowID) %>% group_by(source, Ne_anc, rep) %>%
  summarise(N = n(), g_weighted = sum(g/varg)/sum(1/varg), g_arith = mean(g),
            pct_trim = mean(pct[abs(pct) < 200]), pct_median = median(pct), .groups = "drop")
pooled$rowset <- "all_2301"; pooled_clean$rowset <- "clean_piHe_dfpici"
pooled_all <- bind_rows(pooled, pooled_clean)
write.csv(pooled_all, "tmp/smm_pooled_stable_null.csv", row.names = FALSE)
cat("\n--- Pooled meta-analytic STABLE null across realizations (B3) ---\n")
print(as.data.frame(pooled_all %>% group_by(rowset, Ne_anc) %>%
  summarise(n_real = n(), g_mean = mean(g_weighted), g_sd = sd(g_weighted), g_p025 = quantile(g_weighted, .025), g_p975 = quantile(g_weighted, .975),
            garith_mean = mean(g_arith), garith_sd = sd(g_arith),
            pct_mean = mean(pct_trim), pct_sd = sd(pct_trim), pct_p025 = quantile(pct_trim, .025), pct_p975 = quantile(pct_trim, .975),
            pctmed_mean = mean(pct_median), .groups = "drop") %>% mutate(across(where(is.numeric), ~ round(.x, 4)))))
cat("\nAll Ne pooled (all_2301): g_weighted SD", round(sd(pooled$g_weighted), 4), " 95% range", round(quantile(pooled$g_weighted, c(.025,.975)), 3),
    "; pct_trim SD", round(sd(pooled$pct_trim), 3), " 95% range", round(quantile(pooled$pct_trim, c(.025,.975)), 3), "\n")
cat("All Ne pooled (clean dfpici rows): g_weighted 95% range", round(quantile(pooled_clean$g_weighted, c(.025,.975)), 3),
    "; g_arith 95% range", round(quantile(pooled_clean$g_arith, c(.025,.975)), 3),
    "; pct_trim 95% range", round(quantile(pooled_clean$pct_trim, c(.025,.975)), 3),
    "; pct_median 95% range", round(quantile(pooled_clean$pct_median, c(.025,.975)), 3), "\n")

## ---------------------------------------------------------------- figures
cols <- c("-1" = "red", "0" = "grey", "1" = "navy")
mk_panel <- function(z, side = c("decline","increase")) {
  side <- match.arg(side)
  if (side == "decline") { z$null <- z$q05; lims <- c(-50, 0); beyond <- z$Percent.Change < z$null }
  else { z$null <- z$q95; lims <- c(0, 50); beyond <- z$Percent.Change > z$null }
  ## label only observations beyond the null that are also significant by their own reported error
  ## (Bonferroni; red = decline, navy = increase), plus the kakapo
  lab <- z[beyond & (z$pvalue_color != 0 | grepl("Strigops", z$Binomen.rotl)), ]
  lab <- lab[!duplicated(lab$Binomen.rotl), ]
  lab <- lab[lab$Percent.Change >= lims[1] & lab$Percent.Change <= lims[2] & lab$null >= lims[1] & lab$null <= lims[2], ]
  ggplot(z) +
    geom_abline(alpha = .6) +
    geom_point(aes(y = null, x = Percent.Change, color = factor(pvalue_color)), size = 1.4, alpha = .85) +
    geom_text_repel(data = lab, aes(y = null, x = Percent.Change, label = Binomen.rotl, color = factor(pvalue_color)),
                    size = 2.8, family = FAM, fontface = "italic", max.overlaps = 40, force = 6, force_pull = .2,
                    segment.alpha = .5, min.segment.length = 0) +
    scale_color_manual("Significance", values = cols) +
    coord_cartesian(xlim = lims, ylim = lims) +
    xlab("Observed percent change (%π)") +
    ylab(if (side == "decline") "Sampling null, 5% quantile (%π)" else "Sampling null, 95% quantile (%π)") +
    theme_minimal(base_family = FAM) + theme(legend.position = "none")
}
pfig <- plot_grid(mk_panel(he, "increase"), mk_panel(he, "decline"), ncol = 1, labels = c("c","d"), label_fontfamily = FAM)
dir.create("../figs", showWarnings = FALSE)
ggsave("../figs/null_scenario_SMM.pdf", pfig, height = 8, width = 4)
ggsave("../figs/null_scenario_SMM.png", pfig, height = 8, width = 4, dpi = 200, bg = "white")
## same panels restricted to the 306 observations of the current Fig. 1C,D (for a like-for-like swap)
p306 <- plot_grid(mk_panel(he %>% filter(fig1set), "increase"), mk_panel(he %>% filter(fig1set), "decline"), ncol = 1, labels = c("c","d"), label_fontfamily = FAM)
ggsave("../figs/null_scenario_SMM_306set.pdf", p306, height = 8, width = 4)

## exceedance by generation stratum, both tails
bg <- bygen %>% select(genbin, n, lower_pct, upper_pct) %>%
  pivot_longer(c(lower_pct, upper_pct), names_to = "tail", values_to = "pct") %>%
  mutate(tail = factor(ifelse(tail == "lower_pct", "Decline beyond 5% null", "Increase beyond 95% null"),
                       levels = c("Decline beyond 5% null", "Increase beyond 95% null")))
pstr <- ggplot(bg, aes(x = genbin, y = pct, fill = tail)) +
  geom_col(position = position_dodge(width = .7), width = .65) +
  geom_hline(yintercept = 5, linetype = "dashed", color = "grey30") +
  annotate("text", x = 5.45, y = 6.3, label = "chance (5%)", hjust = 1, size = 3, family = FAM, color = "grey30") +
  geom_text(data = bygen, aes(x = genbin, y = pmax(lower_pct, upper_pct) + 2.5, label = paste0("n=", n)), inherit.aes = FALSE, size = 3, family = FAM) +
  scale_fill_manual("", values = c("red3", "navy")) +
  xlab("Generations between samples") + ylab("Observations beyond the sampling null (%)") +
  theme_minimal(base_family = FAM) + theme(legend.position = "bottom")
ggsave("../figs/null_scenario_SMM_strata.pdf", pstr, height = 3.6, width = 5)
ggsave("../figs/null_scenario_SMM_strata.png", pstr, height = 3.6, width = 5, dpi = 200, bg = "white")
cat("\nDone. Figures: ../figs/null_scenario_SMM.{pdf,png}, ../figs/null_scenario_SMM_306set.pdf, ../figs/null_scenario_SMM_strata.{pdf,png}\n")
