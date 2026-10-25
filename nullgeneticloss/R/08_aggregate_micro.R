## SUPERSEDED by 13_aggregate_micro_matched.R: this script used Early.Error as the SD, which is an SE or CI for 720 of 2,301 rows;
## its Hedges' g outputs (micro_meta_summary.csv, micro_g_vs_change.*) are not cited. Percent-scale outputs unaffected.
##
## 08_aggregate_micro.R
## Aggregate the microsatellite-SMM per-row sweep (sim_msprime_micro.py) into
## Shaw-style meta-analytic effect sizes, as a function of the swept demographic
## unknown: ancestral Ne x fractional size change c.
##
## Same logic as 07_aggregate_matched.R, but on the SMM single-realization sim:
## each rep is one independent noisy realization of the full dataset, so the rep
## index yields a distribution of recovered meta-analytic effects per grid cell.
## Run from nullgeneticloss/ root:  Rscript R/08_aggregate_micro.R

suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(tidyr)
})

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

## ---- Read SMM sweep outputs ----
sim_files <- list.files(file.path(NGL,"tmp"),
                        pattern = "^micro_sweep_Ne.*\\.csv$", full.names = TRUE)
stopifnot(length(sim_files) > 0)
cat("Reading:", paste(basename(sim_files), collapse=", "), "\n")
sim <- do.call(rbind, lapply(sim_files, read.csv, stringsAsFactors = FALSE))
cat(sprintf("Loaded %d sim rows.\n", nrow(sim)))

shaw_meta <- d %>% select(RowID, Early.Sample.N, Recent.Sample.N,
                          Early.Diversity, Recent.Diversity, SD_early, SD_recent,
                          Diversity.Type.Group, Gen.interval)

m <- sim %>%
  filter(!is.na(He_early_sim), !is.na(He_recent_sim), He_early_sim > 1e-9) %>%
  inner_join(shaw_meta, by = "RowID") %>%
  mutate(sim_delta = (He_recent_sim - He_early_sim)/He_early_sim,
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

cat("\n--- Recovered effect by (Ne_anc, change_c), SMM model ---\n")
print(summ, n = 50, digits = 3)

write.csv(agg,  file.path(NGL,"tmp/micro_meta_per_rep.csv"), row.names = FALSE)
write.csv(summ, file.path(NGL,"tmp/micro_meta_summary.csv"), row.names = FALSE)

## ---- Figures ----
theme_paper <- function()
  theme_minimal(base_family = "serif") +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.ticks = element_line(color="grey"), legend.position = "right")

## blue gradient: deeper blue = smaller population (strongest drift/cliff);
## avoids clashing with the red observed-value reference line
NE_COLS <- c("100"   = "#08306b",
             "500"   = "#2166ac",
             "2000"  = "#4f9bd8",
             "10000" = "#9ecae1")

summ$decline_pct <- -summ$change_c * 100   # x-axis: % size decline (neg = growth)

## (A) recovered % change vs size change, colored by Ne
pA <- ggplot(summ, aes(x = decline_pct, y = pct_trim_mean,
                       color = factor(Ne_anc), group = factor(Ne_anc))) +
  geom_hline(yintercept = SHAW_PCT, color = "red", linewidth = .6) +
  geom_hline(yintercept = 0, color = "navy", linetype = "dotted") +
  geom_ribbon(aes(ymin = pct_trim_p025, ymax = pct_trim_p975, fill = factor(Ne_anc)),
              alpha = .15, color = NA) +
  geom_line(linewidth = .8) + geom_point(size = 1.6) +
  scale_color_manual(values = NE_COLS, name = "Ancestral Ne") +
  scale_fill_manual(values = NE_COLS, guide = "none") +
  labs(x = "True population-size decline (%)  [negative = growth]",
       y = "Recovered meta-analytic % change",
       title = "Microsatellite (SMM) model: blind to moderate declines, registers only near-collapse",
       subtitle = sprintf("Red line: Shaw observed clean = %g%%. Each curve = one ancestral Ne (the other unknown).", SHAW_PCT)) +
  theme_paper()
ggsave(file.path(NGL,"figs/micro_pct_vs_change.pdf"), pA, width = 8, height = 5.2)
ggsave(file.path(NGL,"figs/micro_pct_vs_change.png"), pA, width = 8, height = 5.2, dpi = 200)

## (B) recovered Hedges' g vs size change
pB <- ggplot(summ, aes(x = decline_pct, y = g_w_mean,
                       color = factor(Ne_anc), group = factor(Ne_anc))) +
  geom_hline(yintercept = SHAW_G_CLEAN, color = "red", linewidth = .6) +
  geom_hline(yintercept = 0, color = "navy", linetype = "dotted") +
  geom_ribbon(aes(ymin = g_w_p025, ymax = g_w_p975, fill = factor(Ne_anc)),
              alpha = .15, color = NA) +
  geom_line(linewidth = .8) + geom_point(size = 1.6) +
  scale_color_manual(values = NE_COLS, name = "Ancestral Ne") +
  scale_fill_manual(values = NE_COLS, guide = "none") +
  labs(x = "True population-size decline (%)  [negative = growth]",
       y = "Recovered weighted Hedges' g",
       title = "Microsatellite (SMM) model: recovered signal near zero until near-total collapse",
       subtitle = sprintf("Red line: Shaw observed clean g = %g.", SHAW_G_CLEAN)) +
  theme_paper()
ggsave(file.path(NGL,"figs/micro_g_vs_change.pdf"), pB, width = 8, height = 5.2)
ggsave(file.path(NGL,"figs/micro_g_vs_change.png"), pB, width = 8, height = 5.2, dpi = 200)

cat("\nDone. Wrote micro_meta_summary.csv and figs micro_*_vs_change.\n")
