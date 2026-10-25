## 23_detection_floor_fig_locise.R  (A1 integration, 2026-10-25)
## Redraws the per-study detection-floor histogram (supplement Fig. "detection floor") from the loci-based floors of
## 04c_power_loci_based.R (tmp/per_row_power_v3_loci.csv: SE_t = across-locus SD / sqrt(L), floor = 2.8 * SE of the % change),
## replacing figs/detection_floor_v2.pdf, which was drawn from the withdrawn bounded-fraction (binomial) model and carried
## the label "6% (Mualim short-term)"; the 6% reference is Leigh et al. 2019 (audit B9 F-9, B10). Output: figs/detection_floor_v3_loci.{pdf,png}.
suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })
NGL <- if (dir.exists("nullgeneticloss")) "nullgeneticloss" else "."
x <- read.csv(file.path(NGL, "tmp", "per_row_power_v3_loci.csv"), stringsAsFactors = FALSE)
XMAX <- 100
lab <- c("He/pi" = "Expected heterozygosity / nucleotide diversity (He, pi)", "AR/A" = "Allelic richness / allele counts (AR, A)", "Ho" = "Observed heterozygosity (Ho)")
dfig <- x %>%
  filter(is.finite(floor_loci), metric %in% names(lab),
         Marker.Type.Grouped %in% c("Microsatellite", "Allozyme", "SNPs", "Nucleotide", "Haplotype", "AFLP")) %>%
  mutate(Metric = factor(lab[metric], levels = lab[c("He/pi", "AR/A", "Ho")]), floor_plot = pmin(floor_loci, XMAX))
n_trunc <- sum(dfig$floor_loci > XMAX)
med <- dfig %>% group_by(Metric) %>% summarise(m = median(floor_loci), .groups = "drop")
p <- ggplot(dfig, aes(x = floor_plot, fill = Marker.Type.Grouped)) +
  geom_histogram(binwidth = 2, boundary = 0, alpha = 0.7, color = "white") +
  geom_vline(xintercept = 1, color = "navy", linetype = "dashed") +
  geom_vline(xintercept = 6, color = "red",  linetype = "dashed") +
  geom_vline(data = med, aes(xintercept = m), color = "grey30", linetype = "dotted") +
  annotate("text", x = 1.5, y = Inf, vjust = 1.5, hjust = 0, label = "1%", color = "navy", size = 3) +
  annotate("text", x = 6.5, y = Inf, vjust = 3.0, hjust = 0, label = "6% (Leigh et al. 2019)", color = "red", size = 3) +
  scale_x_continuous(limits = c(0, XMAX + 2), breaks = seq(0, XMAX, 20)) +
  facet_wrap(~Metric, ncol = 1, scales = "free_y") +
  labs(x = sprintf("Minimum detectable %% change at 80%% power (values > 100%% shown at 100; n = %d)", n_trunc),
       y = "Number of observations", fill = "Marker",
       title = "Per-study detection floor across the Shaw dataset, by metric",
       subtitle = "Standard error of each time point = across-locus SD / sqrt(L) (Shaw et al.'s effect-size SD and per-locus n); dotted line, median") +
  theme_minimal(base_family = "serif") +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.ticks = element_line(color = "grey"), legend.position = "bottom")
ggsave(file.path(NGL, "figs", "detection_floor_v3_loci.pdf"), p, width = 8, height = 8)
ggsave(file.path(NGL, "figs", "detection_floor_v3_loci.png"), p, width = 8, height = 8, dpi = 200)
cat("rows plotted:", nrow(dfig), "; truncated at 100%:", n_trunc, "\n"); print(med)
