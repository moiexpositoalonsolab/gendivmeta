## NOTE: count-metric rows (AR/A, Ne) superseded by 04b_power_count_metrics.R (Ewens variance); only He/pi/Ho rows of this script are valid.
## 04_power_analysis.R
## Per-row detection power: given Shaw's actual N1, N2, marker, metric,
## what is the minimum % change detectable at 80% power (alpha=0.05, 2-sided)?
##
## We use a simple sampling-noise model:
##   For He / Ho:  SE(He_hat) ≈ sqrt(He * (1-He) / N)  (binomial-ish, conservative)
##   For pi:       SE(pi_hat) ≈ pi / sqrt(L)   (L = number of loci or ~bp/100)
##   For AR / A:   SE(AR_hat) ≈ AR / sqrt(L)   (similar approximation)
## These are rough but anchor a power calculation that respects the data structure.
##
## Detection: |delta| / sqrt(SE_early^2 + SE_recent^2) > z_alpha = 1.96
##   So minimum detectable delta_pct = 100 * z * sqrt(2) * SE / D_baseline

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(tidyr)
})

PROJ <- here::here()   # repo root (run from inside the gendivmeta repo)
NGL  <- file.path(PROJ, "nullgeneticloss")
DATA <- file.path(PROJ, "Supporting Data 3 (systematic review dataset)- Final Dataset.csv")

d <- read.csv(DATA, check.names = TRUE, stringsAsFactors = FALSE)
for (col in c("Early.Sample.N", "Recent.Sample.N", "N.Loci", "N.bp",
              "Early.Diversity", "Recent.Diversity",
              "Early.Error", "Recent.Error")) {
  if (col %in% names(d)) d[[col]] <- suppressWarnings(as.numeric(d[[col]]))
}

## Baseline diversity D_0 used for the % change scaling: use Early.Diversity
d$D0 <- d$Early.Diversity
d$D0[is.na(d$D0) | d$D0 <= 0] <- NA

## Effective sample size N_eff: harmonic mean of early and recent
d$N1 <- pmax(d$Early.Sample.N, 1, na.rm = FALSE)
d$N2 <- pmax(d$Recent.Sample.N, 1, na.rm = FALSE)
d$N_h <- 2 / (1/d$N1 + 1/d$N2)

## L = number of loci (proxy for marker information content)
d$L <- d$N.Loci
d$L[is.na(d$L) | d$L <= 0] <- 1

## SE per metric type
## Group2 (pi, He, h, ...): SE ~ sqrt(D0*(1-D0)/N_h) for He-like;
##                          for pi: SE ~ D0/sqrt(L * N_h), more loci-driven
## We use a unified approximation: SE = sqrt( D0*(1-pmin(D0,0.99)) / (N_h * sqrt(L)) )
se_div <- function(D0, N, L) {
  Dc <- pmin(pmax(D0, 1e-3), 0.999)
  sqrt(Dc * (1 - Dc) / (N * sqrt(pmax(L, 1))))
}

d$SE0 <- se_div(d$D0, d$N_h, d$L)

## SE of difference (assuming early and recent are independent samples)
## SE(D_recent - D_early) ≈ sqrt(2) * SE0 (assuming similar D, N, L)
## SE of percent change: SE_pct = 100 * SE(diff) / D0
d$SE_pct <- 100 * sqrt(2) * d$SE0 / d$D0

## Minimum detectable percent change at alpha=0.05, 2-sided, with z=1.96:
## We want |Z| > 1.96 with prob 0.8, so non-centrality ~ 2.8 → detectable_pct = 2.8 * SE_pct
d$detect_floor_pct <- 2.8 * d$SE_pct

## Cap unrealistic values (rows missing key data)
d$detect_floor_pct[!is.finite(d$detect_floor_pct)] <- NA

## ---- Summary ----
cat("--- Detection floor (minimum detectable % change at 80% power) ---\n")
cat(sprintf("N rows with computable floor: %d / %d\n",
            sum(!is.na(d$detect_floor_pct)), nrow(d)))
qs <- quantile(d$detect_floor_pct, c(0.05, 0.25, 0.5, 0.75, 0.95), na.rm = TRUE)
cat(sprintf("Detection floor quantiles (%% change): 5%%=%.2f  25%%=%.2f  50%%=%.2f  75%%=%.2f  95%%=%.2f\n",
            qs[1], qs[2], qs[3], qs[4], qs[5]))

## What % of rows can detect a "real" decline of 6% (Mualim 2026 short-term)?
target <- 6
detectable_real <- mean(d$detect_floor_pct < target, na.rm = TRUE)
cat(sprintf("\nAssuming Mualim 2026 expected short-term decline of %g%%:\n", target))
cat(sprintf("  Fraction of Shaw rows that could detect this individually: %.1f%%\n",
            100 * detectable_real))

## What fraction can detect 1% decline?
detect_1pct <- mean(d$detect_floor_pct < 1, na.rm = TRUE)
cat(sprintf("  Fraction of rows that could detect 1%% individually: %.1f%%\n",
            100 * detect_1pct))

## By marker
by_marker <- d %>%
  filter(!is.na(detect_floor_pct)) %>%
  group_by(Marker.Type.Grouped) %>%
  summarise(N = n(),
            median_floor = median(detect_floor_pct, na.rm = TRUE),
            p25_floor    = quantile(detect_floor_pct, 0.25, na.rm = TRUE),
            p75_floor    = quantile(detect_floor_pct, 0.75, na.rm = TRUE),
            pct_detect_6 = 100 * mean(detect_floor_pct < 6, na.rm = TRUE),
            .groups = "drop") %>%
  arrange(desc(N))
cat("\n--- Detection floor by marker type ---\n")
print(by_marker)

## By metric group
by_metric <- d %>%
  filter(!is.na(detect_floor_pct)) %>%
  group_by(Diversity.Type.Group) %>%
  summarise(N = n(),
            median_floor = median(detect_floor_pct, na.rm = TRUE),
            p25_floor    = quantile(detect_floor_pct, 0.25, na.rm = TRUE),
            p75_floor    = quantile(detect_floor_pct, 0.75, na.rm = TRUE),
            pct_detect_6 = 100 * mean(detect_floor_pct < 6, na.rm = TRUE),
            .groups = "drop")
cat("\n--- Detection floor by metric group ---\n")
print(by_metric)

write.csv(by_marker, file.path(NGL, "tmp/power_by_marker.csv"), row.names = FALSE)
write.csv(by_metric, file.path(NGL, "tmp/power_by_metric.csv"), row.names = FALSE)

## ---- Figure: distribution of detection floors with reference lines ----
theme_paper <- function() {
  theme_minimal(base_family = "serif") +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.ticks = element_line(color = "grey"),
          legend.position = "bottom")
}

dfig <- d %>%
  filter(!is.na(detect_floor_pct), detect_floor_pct < 100,
         Marker.Type.Grouped %in% c("Microsatellite", "Allozyme", "SNPs",
                                     "Nucleotide", "Haplotype"))

p <- ggplot(dfig, aes(x = detect_floor_pct,
                      fill = Marker.Type.Grouped)) +
  geom_histogram(bins = 60, alpha = 0.7, color = "white") +
  geom_vline(xintercept = 1,  color = "navy",     linetype = "dashed") +
  geom_vline(xintercept = 6,  color = "red",      linetype = "dashed") +
  geom_vline(xintercept = 14, color = "darkred",  linetype = "dashed") +
  annotate("text", x = 1.1,  y = Inf, vjust = 1.5, hjust = 0,
           label = "1% (cited Shaw signal)", color = "navy", size = 3) +
  annotate("text", x = 6.1,  y = Inf, vjust = 3.0, hjust = 0,
           label = "6% (Mualim short-term)", color = "red", size = 3) +
  annotate("text", x = 14.1, y = Inf, vjust = 4.5, hjust = 0,
           label = "14% (mid-term)", color = "darkred", size = 3) +
  scale_x_continuous(limits = c(0, 50)) +
  facet_wrap(~Marker.Type.Grouped, scales = "free_y") +
  labs(x = "Minimum detectable % change at 80% power",
       y = "Number of observations",
       title = "Detection floor across the Shaw dataset",
       subtitle = "Most observations cannot individually detect Mualim 2026's expected short-term decline (6%)") +
  theme_paper() +
  theme(legend.position = "none")

ggsave(file.path(NGL, "figs/detection_floor.pdf"), p, width = 8, height = 6)
ggsave(file.path(NGL, "figs/detection_floor.png"), p, width = 8, height = 6, dpi = 200)

## Save per-row power for downstream
write.csv(d %>%
            select(PaperID, RowID, Binomen.rotl, Diversity.Type, Diversity.Type.Group,
                   Marker.Type.Grouped, N1, N2, L, D0, SE_pct, detect_floor_pct),
          file.path(NGL, "tmp/per_row_power.csv"), row.names = FALSE)

cat("\nDone.\n")
