#!/usr/bin/env Rscript
#
# Improved ablation figure with CIs and significance, plus per-metric figure
#

library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)

setwd(here::here())
source("functions-gendivmeta.R")
dir.create("tmp/ablation", showWarnings = FALSE, recursive = TRUE)

# Load results
abl <- read.csv("tmp/ablation/ablation_results.csv")
met <- read.csv("tmp/ablation/per_metric_results.csv")

# ============================================================================
# FIGURE 1: Ablation comparison — MCMCglmm vs arithmetic mean
# (drop weighted z-test from main figure since it has outlier issues
#  due to single high-precision studies dominating)
# ============================================================================

abl_plot <- abl %>%
  mutate(
    ablation_short = gsub("^[0-9]+_", "", ablation),
    # CIs for arithmetic mean
    arith_lower = arith_mean - 1.96 * arith_se,
    arith_upper = arith_mean + 1.96 * arith_se,
    arith_sig_label = ifelse(arith_sig, "*", ""),
    mcmc_sig_label = ifelse(mcmc_sig, "*", ""),
    # Label showing N
    label = sprintf("%s (N=%d)", ablation_short, N)
  )

# Reshape for faceted or multi-method plot
arith_df <- abl_plot %>%
  select(label, N, estimate = arith_mean, lower = arith_lower,
         upper = arith_upper, sig = arith_sig) %>%
  mutate(method = "Arithmetic mean ± 95% CI")

mcmc_df <- abl_plot %>%
  select(label, N, estimate = mcmc_mean, lower = mcmc_lower,
         upper = mcmc_upper, sig = mcmc_sig) %>%
  mutate(method = "MCMCglmm (Shaw prior) ± 95% HPI")

plot_df <- bind_rows(arith_df, mcmc_df) %>%
  filter(!is.na(estimate))

p1 <- ggplot(plot_df, aes(x = estimate, y = reorder(label, -N),
                            color = method, shape = method)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.5) +
  geom_errorbar(aes(xmin = lower, xmax = upper),
                 width = 0.3, position = position_dodge(width = 0.5),
                 linewidth = 0.4, alpha = 0.6, orientation = "y") +
  geom_point(size = 2.5, position = position_dodge(width = 0.5)) +
  # Mark significance with open circles for non-significant
  geom_point(data = plot_df %>% filter(!sig),
             aes(x = estimate, y = reorder(label, -N)),
             shape = 1, size = 2.5,
             position = position_dodge(width = 0.5)) +
  scale_color_manual(values = c("Arithmetic mean ± 95% CI" = "grey30",
                                "MCMCglmm (Shaw prior) ± 95% HPI" = "#B2182B")) +
  scale_shape_manual(values = c("Arithmetic mean ± 95% CI" = 16,
                                "MCMCglmm (Shaw prior) ± 95% HPI" = 15)) +
  labs(x = "Estimated mean Hedges' g",
       y = NULL,
       color = "Method", shape = "Method",
       title = "Ablation experiments: estimated genetic diversity trend",
       subtitle = "Filled = significant; open = non-significant (95% level)") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom",
        panel.grid.major.y = element_line(color = "grey92"),
        panel.grid.minor = element_blank())

ggsave("tmp/ablation/fig_ablation_with_CI.pdf", p1, width = 10, height = 8)
cat("Saved: tmp/ablation/fig_ablation_with_CI.pdf\n")


# ============================================================================
# FIGURE 2: Per-metric breakdown
# ============================================================================

met_plot <- met %>%
  mutate(
    label = sprintf("%s (N=%d)", metric, N),
    sig_label = ifelse(wt_sig, "*", "ns"),
    fill_color = case_when(
      wt_sig & direction == "decline" ~ "Significant decline",
      wt_sig & direction == "increase" ~ "Significant increase",
      TRUE ~ "Non-significant"
    )
  )

p2 <- ggplot(met_plot, aes(x = wt_mean, y = reorder(label, wt_mean),
                             fill = fill_color)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_col(alpha = 0.8, width = 0.7) +
  geom_text(aes(label = sprintf("%.0f%%", prop_negative * 100),
                x = ifelse(wt_mean < 0, wt_mean - 0.02, wt_mean + 0.02)),
            size = 3, color = "grey30",
            hjust = ifelse(met_plot$wt_mean < 0, 1, 0)) +
  scale_fill_manual(values = c("Significant decline" = "#B2182B",
                               "Significant increase" = "#2166AC",
                               "Non-significant" = "grey60")) +
  labs(x = "Weighted mean Hedges' g (inverse-variance)",
       y = NULL,
       fill = "Trend",
       title = "Per-metric type: direction and significance of genetic change",
       subtitle = "Numbers show % of studies with negative Hedges' g") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom",
        panel.grid.major.y = element_line(color = "grey92"))

ggsave("tmp/ablation/fig_per_metric_breakdown.pdf", p2, width = 9, height = 7)
cat("Saved: tmp/ablation/fig_per_metric_breakdown.pdf\n")


# ============================================================================
# FIGURE 3: The generation interval skewness problem
# ============================================================================

d <- read.csv("Supporting Data 3 (systematic review dataset)- Final Dataset.csv")
d$Gen.interval <- as.numeric(d$Gen.interval)

gen_data <- d$Gen.interval[!is.na(d$Gen.interval)]
gen_mean <- mean(gen_data)
gen_median <- median(gen_data)

p3 <- ggplot(data.frame(x = gen_data), aes(x = x)) +
  geom_histogram(bins = 100, fill = "grey70", color = "white", linewidth = 0.2) +
  geom_vline(xintercept = gen_mean, color = "#B2182B", linewidth = 1, linetype = "solid") +
  geom_vline(xintercept = gen_median, color = "#2166AC", linewidth = 1, linetype = "solid") +
  annotate("text", x = gen_mean + 5, y = Inf, vjust = 2,
           label = sprintf("Mean = %.1f", gen_mean), color = "#B2182B", size = 4) +
  annotate("text", x = gen_median + 5, y = Inf, vjust = 4,
           label = sprintf("Median = %.1f", gen_median), color = "#2166AC", size = 4) +
  annotate("text", x = 200, y = Inf, vjust = 2,
           label = sprintf("Skewness = %.1f",
                           mean(((gen_data - gen_mean) / sd(gen_data))^3)),
           size = 3.5, color = "grey30") +
  scale_x_continuous(limits = c(0, 300)) +
  labs(x = "Generation interval (generations)",
       y = "Number of studies",
       title = "Distribution of generation intervals in Shaw et al. dataset",
       subtitle = "Extreme right skew: mean-centering biases MCMCglmm intercept") +
  theme_minimal(base_size = 11)

ggsave("tmp/ablation/fig_gen_interval_skew.pdf", p3, width = 8, height = 5)
cat("Saved: tmp/ablation/fig_gen_interval_skew.pdf\n")


# ============================================================================
# FIGURE 4: Combined summary panel
# ============================================================================

# Key comparison: all_data vs combined_clean_piHeARA
key_rows <- abl %>%
  filter(ablation %in% c("0_all_data", "6_AR_A_only", "5_pi_He_only",
                          "14_combined_clean", "15_combined_clean_piHeARA",
                          "10_Group3_only", "11_Group4_only")) %>%
  mutate(ablation_short = gsub("^[0-9]+_", "", ablation))

cat("\n=== KEY COMPARISON TABLE ===\n")
cat("Ablation | N | Arith.mean | MCMCglmm | MCMC.sig | Wt.z.mean | Prop.neg\n")
for (i in 1:nrow(key_rows)) {
  r <- key_rows[i, ]
  cat(sprintf("%-30s | %4d | %7.4f | %7.4f | %-5s | %8.4f | %.1f%%\n",
              r$ablation_short, r$N, r$arith_mean, r$mcmc_mean,
              ifelse(r$mcmc_sig, "YES", "no"),
              r$wt_mean, r$prop_negative * 100))
}

cat("\nDone generating figures!\n")
