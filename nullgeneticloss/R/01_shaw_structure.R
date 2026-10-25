## 01_shaw_structure.R
## Characterize the Shaw et al. 2025 dataset structure for matched simulations.
## Outputs go to nullgeneticloss/tmp/ and nullgeneticloss/figs/

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(tidyr)
})

PROJ <- here::here()   # repo root (run from inside the gendivmeta repo)
NGL  <- file.path(PROJ, "nullgeneticloss")
DATA <- file.path(PROJ, "Supporting Data 3 (systematic review dataset)- Final Dataset.csv")

d <- read.csv(DATA, check.names = TRUE, stringsAsFactors = FALSE)

cat(sprintf("Loaded Shaw dataset: %d rows, %d cols\n", nrow(d), ncol(d)))
cat(sprintf("Unique species (Binomen.rotl): %d\n",
            length(unique(d$Binomen.rotl))))
cat(sprintf("Unique papers (PaperID): %d\n",
            length(unique(d$PaperID))))

## ---- Generation interval distribution ----
gen <- d$Gen.interval[!is.na(d$Gen.interval)]
gen_summary <- data.frame(
  n          = length(gen),
  mean       = mean(gen),
  median     = median(gen),
  p25        = quantile(gen, 0.25),
  p75        = quantile(gen, 0.75),
  p95        = quantile(gen, 0.95),
  pct_le1    = mean(gen <= 1) * 100,
  pct_le2    = mean(gen <= 2) * 100,
  pct_le5    = mean(gen <= 5) * 100,
  pct_le10   = mean(gen <= 10) * 100,
  skewness   = mean(((gen - mean(gen))/sd(gen))^3)
)
cat("\n--- Generation interval ---\n")
print(gen_summary)

## ---- Diversity metric breakdown ----
metric_tab <- d %>%
  count(Diversity.Type, Diversity.Type.Group, sort = TRUE) %>%
  mutate(pct = round(100 * n / nrow(d), 2))
cat("\n--- Top 20 diversity metrics ---\n")
print(head(metric_tab, 20))

dgroup_tab <- d %>%
  count(Diversity.Type.Group, sort = TRUE) %>%
  mutate(pct = round(100 * n / nrow(d), 2))
cat("\n--- Diversity type group ---\n")
print(dgroup_tab)

## ---- Marker breakdown ----
marker_tab <- d %>%
  count(Marker.Type.Grouped, sort = TRUE) %>%
  mutate(pct = round(100 * n / nrow(d), 2))
cat("\n--- Marker type ---\n")
print(marker_tab)

## ---- Sample sizes (coerce to numeric; some columns may be character) ----
for (col in c("Early.Sample.N", "Recent.Sample.N", "N.Loci", "N.bp",
              "Early.Ne", "Recent.Ne", "Early.Diversity", "Recent.Diversity",
              "Early.Error", "Recent.Error")) {
  if (col %in% names(d)) d[[col]] <- suppressWarnings(as.numeric(d[[col]]))
}
sn_summary <- d %>%
  summarise(
    early_n_median   = median(Early.Sample.N, na.rm = TRUE),
    early_n_mean     = mean(Early.Sample.N, na.rm = TRUE),
    early_n_p25      = quantile(Early.Sample.N, 0.25, na.rm = TRUE),
    early_n_p75      = quantile(Early.Sample.N, 0.75, na.rm = TRUE),
    recent_n_median  = median(Recent.Sample.N, na.rm = TRUE),
    nloci_median     = median(N.Loci, na.rm = TRUE),
    nloci_p25        = quantile(N.Loci, 0.25, na.rm = TRUE),
    nloci_p75        = quantile(N.Loci, 0.75, na.rm = TRUE),
    nbp_median       = median(N.bp, na.rm = TRUE)
  )
cat("\n--- Sample sizes ---\n")
print(sn_summary)

## ---- Ne availability ----
cat("\n--- Ne availability ---\n")
cat(sprintf("Rows with Early.Ne: %d (%.1f%%)\n",
            sum(!is.na(d$Early.Ne)), mean(!is.na(d$Early.Ne))*100))
cat(sprintf("Rows with Recent.Ne: %d (%.1f%%)\n",
            sum(!is.na(d$Recent.Ne)), mean(!is.na(d$Recent.Ne))*100))

if (sum(!is.na(d$Early.Ne)) > 0) {
  ne <- d$Early.Ne[!is.na(d$Early.Ne) & d$Early.Ne > 0]
  cat(sprintf("Early.Ne: median=%.0f, p25=%.0f, p75=%.0f, p95=%.0f, max=%.0f\n",
              median(ne), quantile(ne, 0.25), quantile(ne, 0.75),
              quantile(ne, 0.95), max(ne)))
}

## ---- Cross-tabulation: metric × generation interval bin ----
d2 <- d %>%
  mutate(gen_bin = cut(Gen.interval,
                       breaks = c(-Inf, 1, 2, 5, 10, 50, Inf),
                       labels = c("<=1", "1-2", "2-5", "5-10", "10-50", ">50")))
mxg <- d2 %>%
  filter(!is.na(gen_bin), !is.na(Diversity.Type.Group)) %>%
  count(Diversity.Type.Group, gen_bin) %>%
  pivot_wider(names_from = gen_bin, values_from = n, values_fill = 0)
cat("\n--- Metric × generation bin ---\n")
print(mxg)

## ---- Save summaries ----
write.csv(gen_summary,  file.path(NGL, "tmp/gen_summary.csv"),  row.names = FALSE)
write.csv(metric_tab,   file.path(NGL, "tmp/metric_tab.csv"),   row.names = FALSE)
write.csv(dgroup_tab,   file.path(NGL, "tmp/dgroup_tab.csv"),   row.names = FALSE)
write.csv(marker_tab,   file.path(NGL, "tmp/marker_tab.csv"),   row.names = FALSE)
write.csv(sn_summary,   file.path(NGL, "tmp/sn_summary.csv"),   row.names = FALSE)
write.csv(mxg,          file.path(NGL, "tmp/metric_x_gen.csv"), row.names = FALSE)

## ---- Figures ----
theme_paper <- function() {
  theme_minimal(base_family = "serif") +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.ticks       = element_line(color = "grey"),
          axis.ticks.length = unit(0.1, "cm"),
          legend.position  = "bottom")
}

p_gen <- ggplot(data.frame(g = gen[gen < 100]), aes(x = g)) +
  geom_histogram(bins = 80, fill = "grey60", color = "white", linewidth = 0.2) +
  geom_vline(xintercept = 2, linetype = "dashed", color = "red") +
  geom_vline(xintercept = median(gen), linetype = "dashed", color = "navy") +
  labs(x = "Generation interval", y = "Number of observations",
       title = sprintf("Shaw et al. dataset (N=%d, %d species)",
                       nrow(d), length(unique(d$Binomen.rotl))),
       subtitle = sprintf("Median = %.1f gen | %.1f%% ≤ 2 gen | red = 2 gen threshold",
                          median(gen), mean(gen <= 2) * 100)) +
  theme_paper()

ggsave(file.path(NGL, "figs/gen_interval_hist.pdf"),
       p_gen, width = 6, height = 4)

p_metric <- d %>%
  count(Diversity.Type.Group) %>%
  filter(!is.na(Diversity.Type.Group)) %>%
  mutate(Diversity.Type.Group = reorder(Diversity.Type.Group, n)) %>%
  ggplot(aes(x = n, y = Diversity.Type.Group)) +
  geom_col(fill = "grey60") +
  geom_text(aes(label = n), hjust = -0.1, size = 3) +
  labs(x = "N observations", y = NULL,
       title = "Shaw dataset: diversity metric groups") +
  theme_paper()

ggsave(file.path(NGL, "figs/metric_groups.pdf"),
       p_metric, width = 6, height = 4)

cat("\nDone. Outputs in", file.path(NGL, "tmp/"), "and", file.path(NGL, "figs/"), "\n")
