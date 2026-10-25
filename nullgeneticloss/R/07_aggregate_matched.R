## 07_aggregate_matched.R
## Aggregate the fully-matched per-row sweep (sim_msprime_matched.py) into
## Shaw-style meta-analytic effect sizes, as a function of the swept demographic
## unknown: ancestral Ne x fractional size change c.
##
## Design is taken from the data (N1, N2, loci, gen interval, early diversity);
## only the population trajectory is unknown and is gridded. No external decline
## calibration (decoupled from Mualim 2026).
##
## For each (Ne_anc, change_c, rep): convert each row's simulated relative change
## into a synthetic Recent.Diversity on the data scale, compute Hedges' g and %
## change per row with the data's actual SDs and Ns, pool across rows. The rep
## index yields a distribution of recovered meta-analytic effects per grid cell.

suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(tidyr)
})

## Run from nullgeneticloss/ root (the old absolute path predates the move
## under masterprojects/ and is dead).
NGL  <- "."
DATA <- file.path("..", "Supporting Data 3 (systematic review dataset)- Final Dataset.csv")

SHAW_G_FULL  <- -0.117
SHAW_G_CLEAN <- -0.084
SHAW_PCT     <- -1.40

## ---- Load data, coerce, impute SDs (Group1/2/3) ----
d <- read.csv(DATA, check.names = TRUE, stringsAsFactors = FALSE)
for (col in c("Early.Sample.N","Recent.Sample.N","N.Loci",
              "Early.Diversity","Recent.Diversity","Early.Error","Recent.Error"))
  if (col %in% names(d)) d[[col]] <- suppressWarnings(as.numeric(d[[col]]))

imp <- d %>%
  filter(Diversity.Type.Group %in% c("Group1","Group2","Group3"),
         Early.Diversity > 0, Recent.Diversity > 0) %>%
  group_by(Diversity.Type.Group) %>%
  summarise(med_e = median(Early.Error[Early.Error > 0],  na.rm = TRUE),
            med_r = median(Recent.Error[Recent.Error > 0], na.rm = TRUE),
            .groups = "drop")
d <- d %>% left_join(imp, by = "Diversity.Type.Group") %>%
  mutate(SD_early  = ifelse(is.na(Early.Error)  | Early.Error  <= 0, med_e, Early.Error),
         SD_recent = ifelse(is.na(Recent.Error) | Recent.Error <= 0, med_r, Recent.Error))

compute_hedges <- function(M1, M2, SD1, SD2, N1, N2) {
  pooled <- pmax(sqrt(((N1-1)*SD1^2 + (N2-1)*SD2^2) / (N1+N2-2)), 1e-9)
  d_es <- (M2 - M1) / pooled
  J <- 1 - 3/(4*(N1+N2) - 9)
  g <- J * d_es
  v <- (N1+N2)/(N1*N2) + g^2/(2*(N1+N2-2))
  list(g = g, var = v)
}

## ---- Read matched sweep outputs ----
sim_files <- list.files(file.path(NGL,"tmp"),
                        pattern = "^msprime_matched_Ne.*\\.csv$", full.names = TRUE)
stopifnot(length(sim_files) > 0)
cat("Reading:", paste(basename(sim_files), collapse=", "), "\n")
sim <- do.call(rbind, lapply(sim_files, read.csv, stringsAsFactors = FALSE))
cat(sprintf("Loaded %d sim rows.\n", nrow(sim)))

shaw_meta <- d %>% select(RowID, Early.Sample.N, Recent.Sample.N,
                          Early.Diversity, Recent.Diversity, SD_early, SD_recent,
                          Diversity.Type.Group, Gen.interval)

m <- sim %>%
  filter(!is.na(M_early_obs), !is.na(M_recent_obs), M_early_obs > 1e-9) %>%
  inner_join(shaw_meta, by = "RowID") %>%
  mutate(sim_delta = (M_recent_obs - M_early_obs)/M_early_obs,
         synth_recent = Early.Diversity * (1 + sim_delta))

es <- compute_hedges(m$Early.Diversity, m$synth_recent,
                     m$SD_early, m$SD_recent, m$Early.Sample.N, m$Recent.Sample.N)
m$g <- es$g; m$varg <- es$var; m$pct <- 100*m$sim_delta
m <- m[is.finite(m$g) & is.finite(m$varg) & m$varg > 0 &
       is.finite(m$pct) & abs(m$pct) < 1000, ]
cat(sprintf("%d clean per-row results.\n", nrow(m)))

## ---- Pool across rows per (Ne_anc, change_c, rep) ----
agg <- m %>%
  group_by(Ne_anc, change_c, rep) %>%
  summarise(N = n(),
            g_weighted = sum(g/varg)/sum(1/varg),
            g_arith    = mean(g),
            pct_trim   = mean(pct[abs(pct) < 200]),
            pct_median = median(pct), .groups = "drop")

summ <- agg %>%
  group_by(Ne_anc, change_c) %>%
  summarise(n_reps = n(),
            g_w_mean = mean(g_weighted),
            g_w_p025 = quantile(g_weighted, .025),
            g_w_p975 = quantile(g_weighted, .975),
            pct_trim_mean = mean(pct_trim),
            pct_trim_p025 = quantile(pct_trim, .025),
            pct_trim_p975 = quantile(pct_trim, .975),
            p_below_g   = mean(g_weighted <= SHAW_G_CLEAN),
            p_below_pct = mean(pct_trim   <= SHAW_PCT),
            .groups = "drop") %>%
  arrange(Ne_anc, desc(change_c))

cat("\n--- Recovered effect by (Ne_anc, change_c) ---\n"); print(summ, n = 50, digits = 3)

write.csv(agg,  file.path(NGL,"tmp/matched_meta_per_rep.csv"), row.names = FALSE)
write.csv(summ, file.path(NGL,"tmp/matched_meta_summary.csv"), row.names = FALSE)

## ---- Figures ----
theme_paper <- function()
  theme_minimal(base_family = "serif") +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.ticks = element_line(color="grey"), legend.position = "right")

summ$decline_pct <- -summ$change_c * 100   # x-axis: % size decline (neg = growth)

## (A) recovered % change vs size change, faceted/colored by Ne
pA <- ggplot(summ, aes(x = decline_pct, y = pct_trim_mean,
                       color = factor(Ne_anc), group = factor(Ne_anc))) +
  geom_hline(yintercept = SHAW_PCT, color = "red", linewidth = .6) +
  geom_hline(yintercept = 0, color = "navy", linetype = "dotted") +
  geom_ribbon(aes(ymin = pct_trim_p025, ymax = pct_trim_p975, fill = factor(Ne_anc)),
              alpha = .15, color = NA) +
  geom_line(linewidth = .8) + geom_point(size = 1.6) +
  scale_color_manual(values = c("grey60","#1f3b6e","#b22222"), name = "Ancestral Ne") +
  scale_fill_manual(values = c("grey60","#1f3b6e","#b22222"), guide = "none") +
  labs(x = "True population-size decline (%)  [negative = growth]",
       y = "Recovered meta-analytic % change",
       title = "The meta-analysis is blind to moderate declines; it registers only near-total collapse",
       subtitle = sprintf("Red line: Shaw observed clean = %g%%. Each curve = one ancestral Ne (the other unknown).", SHAW_PCT)) +
  theme_paper()
ggsave(file.path(NGL,"figs/matched_pct_vs_change.pdf"), pA, width = 8, height = 5.2)
ggsave(file.path(NGL,"figs/matched_pct_vs_change.png"), pA, width = 8, height = 5.2, dpi = 200)

## (B) recovered Hedges' g vs size change
pB <- ggplot(summ, aes(x = decline_pct, y = g_w_mean,
                       color = factor(Ne_anc), group = factor(Ne_anc))) +
  geom_hline(yintercept = SHAW_G_CLEAN, color = "red", linewidth = .6) +
  geom_hline(yintercept = 0, color = "navy", linetype = "dotted") +
  geom_ribbon(aes(ymin = g_w_p025, ymax = g_w_p975, fill = factor(Ne_anc)),
              alpha = .15, color = NA) +
  geom_line(linewidth = .8) + geom_point(size = 1.6) +
  scale_color_manual(values = c("grey60","#1f3b6e","#b22222"), name = "Ancestral Ne") +
  scale_fill_manual(values = c("grey60","#1f3b6e","#b22222"), guide = "none") +
  labs(x = "True population-size decline (%)  [negative = growth]",
       y = "Recovered weighted Hedges' g",
       title = "Recovered signal stays near zero until the population nearly collapses",
       subtitle = sprintf("Red line: Shaw observed clean g = %g. Observed value reached only by severe (~66-93%%) decline, depending on unknown Ne.", SHAW_G_CLEAN)) +
  theme_paper()
ggsave(file.path(NGL,"figs/matched_g_vs_change.pdf"), pB, width = 8, height = 5.2)
ggsave(file.path(NGL,"figs/matched_g_vs_change.png"), pB, width = 8, height = 5.2, dpi = 200)

cat("\nDone. Wrote matched_meta_summary.csv and figs matched_*_vs_change.\n")
