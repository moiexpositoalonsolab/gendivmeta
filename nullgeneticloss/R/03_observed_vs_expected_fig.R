## 03_observed_vs_expected_fig.R
## Headline figure: observed % change in Shaw vs predicted % change under
## (a) stable-Ne null, (b) realistic decline scenario from Mualim 2026.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(tidyr)
})

PROJ <- here::here()   # repo root (run from inside the gendivmeta repo)
NGL  <- file.path(PROJ, "nullgeneticloss")

d <- read.csv(file.path(NGL, "tmp/expected_per_row.csv"))

theme_paper <- function() {
  theme_minimal(base_family = "serif") +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.ticks       = element_line(color = "grey"),
          axis.ticks.length = unit(0.1, "cm"),
          legend.position  = "bottom",
          plot.title       = element_text(face = "bold"))
}

## Restrict to π/He and AR/A groups (the metrics with theoretical predictions)
df <- d %>% filter(Diversity.Type.Group %in% c("Group1", "Group2"))

## Bin by generation interval; trim observed at ±100% for visualization
df <- df %>%
  mutate(gen_bin = cut(t_gen,
                       breaks = c(0, 1, 2, 5, 10, 200),
                       labels = c("<=1", "1-2", "2-5", "5-10", "10+")),
         obs_pct_trim = ifelse(abs(obs_pct) > 100, NA, obs_pct))

## Aggregate
summ <- df %>%
  group_by(gen_bin) %>%
  summarise(
    N        = n(),
    obs_m    = mean(obs_pct_trim, na.rm = TRUE),
    obs_se   = sd(obs_pct_trim, na.rm = TRUE) / sqrt(sum(!is.na(obs_pct_trim))),
    pred_S1  = mean(expected_pct_S1, na.rm = TRUE),
    pred_S2  = mean(expected_pct_S2, na.rm = TRUE),
    pred_S3  = mean(expected_pct_S3, na.rm = TRUE),
    .groups = "drop")

## Long format for plotting
plot_df <- summ %>%
  pivot_longer(c(obs_m, pred_S1, pred_S2, pred_S3),
               names_to = "kind", values_to = "value") %>%
  mutate(kind = factor(kind,
                       levels = c("pred_S1", "pred_S2", "pred_S3", "obs_m"),
                       labels = c("Expected: stable-Ne (drift only)",
                                  "Expected: 50% area loss (mean Fst)",
                                  "Expected: heterogeneous decline",
                                  "Observed (Shaw et al.)")))

p <- ggplot(plot_df, aes(x = gen_bin, y = value, color = kind, group = kind, shape = kind)) +
  geom_hline(yintercept = 0, color = "grey50", linetype = "dashed") +
  geom_line(linewidth = 0.8) +
  geom_point(size = 3) +
  scale_color_manual(values = c("Expected: stable-Ne (drift only)" = "navy",
                                "Expected: 50% area loss (mean Fst)" = "red",
                                "Expected: heterogeneous decline"  = "darkred",
                                "Observed (Shaw et al.)"           = "black"),
                     name = NULL) +
  scale_shape_manual(values = c(16, 17, 17, 15), name = NULL) +
  labs(x = "Generation interval (study temporal span)",
       y = "Mean % change in within-pop diversity (π / He / AR / A)",
       title = "Shaw et al. observations are consistent with a stable-Ne null,",
       subtitle = "not with realistic decline scenarios from population genetic theory") +
  theme_paper() +
  theme(legend.direction = "vertical")

ggsave(file.path(NGL, "figs/observed_vs_expected.pdf"), p, width = 7, height = 5)
ggsave(file.path(NGL, "figs/observed_vs_expected.png"), p, width = 7, height = 5, dpi = 200)

## Also: scatter showing each row
df_sc <- df %>%
  filter(!is.na(obs_pct_trim)) %>%
  mutate(t_gen_log = log10(pmax(t_gen, 0.1)))

p2 <- ggplot(df_sc, aes(x = t_gen_log, y = obs_pct_trim)) +
  geom_hline(yintercept = 0, color = "grey50", linetype = "dashed") +
  geom_point(alpha = 0.15, color = "grey50", size = 0.6) +
  ## stable-Ne expectation as line
  geom_line(aes(y = expected_pct_S1, group = 1), color = "navy", linewidth = 0.8) +
  ## decline expectation as line
  geom_line(aes(y = expected_pct_S2, group = 1), color = "red", linewidth = 0.8) +
  scale_x_continuous(breaks = log10(c(0.1, 1, 2, 5, 10, 100)),
                     labels = c("0.1", "1", "2", "5", "10", "100")) +
  coord_cartesian(ylim = c(-50, 50)) +
  labs(x = "Generation interval (log scale)",
       y = "% change in diversity",
       title = "Observed change vs. theoretical predictions",
       subtitle = "Navy: stable-Ne drift expectation. Red: realistic decline (50% area, mean Fst). Grey: Shaw observations.") +
  theme_paper()

ggsave(file.path(NGL, "figs/scatter_obs_vs_expected.pdf"), p2, width = 7, height = 5)

cat("\n--- Summary table for paper ---\n")
print(summ)
write.csv(summ, file.path(NGL, "tmp/headline_summary.csv"), row.names = FALSE)

cat("\nFigure outputs:\n")
cat("  figs/observed_vs_expected.pdf\n")
cat("  figs/observed_vs_expected.png\n")
cat("  figs/scatter_obs_vs_expected.pdf\n")
