## 18_sampling_variance.R -- figure + floor table from scripts/sim_variance_n_L.py output
## (B5 audit, 2026-10-25). Run from nullgeneticloss/:  Rscript R/18_sampling_variance.R
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(tidyr)})
NGL <- "."
s <- read.csv(file.path(NGL, "tmp", "sampling_variance_n_L.csv"))
main <- s %>% filter(Ne == 2000, t == 2)
lab <- c(He = "He (microsatellite, SMM)", pi = "pi (sequence, theta = 5 per locus)",
         K = "Allele number K (raw)", AR20 = "Rarefied allelic richness (20 ind.)")
main$metric <- factor(main$metric, levels = names(lab), labels = lab)
long <- main %>% select(n, L, metric, sd_pct_paired, sd_pct_unpaired) %>%
  pivot_longer(c(sd_pct_paired, sd_pct_unpaired), names_to = "design", values_to = "sd") %>%
  mutate(design = ifelse(design == "sd_pct_paired", "paired (same loci twice)", "unpaired (independent loci)"))
p1 <- ggplot(long %>% filter(L == 10), aes(n, sd, colour = design)) + geom_line() + geom_point() +
  geom_vline(xintercept = 40, linetype = 2, colour = "#6ABD45") +
  scale_x_log10() + scale_y_log10() + facet_wrap(~metric, scales = "free_y") +
  labs(x = "Individuals per time point (n), L = 10 loci", y = "SD of % change between time points",
       title = "Sampling noise of temporal change vs number of individuals") + theme_minimal(base_size = 10)
p2 <- ggplot(long %>% filter(n == 40), aes(L, sd, colour = design)) + geom_line() + geom_point() +
  geom_vline(xintercept = 10, linetype = 2, colour = "#6ABD45") +
  scale_x_log10() + scale_y_log10() + facet_wrap(~metric, scales = "free_y") +
  labs(x = "Independent loci (L), n = 40 individuals", y = "SD of % change between time points",
       title = "Sampling noise of temporal change vs number of loci") + theme_minimal(base_size = 10)
pdf(file.path(NGL, "figs", "sampling_variance_n_L.pdf"), width = 9, height = 10); print(p1); print(p2); dev.off()
png(file.path(NGL, "figs", "sampling_variance_n_L.png"), width = 1800, height = 2000, res = 200); print(p1); print(p2); dev.off()
## floors: minimum detectable change at 80% power (two-sided 0.05) = 2.80 x SD of the change
fl <- main %>% mutate(floor_paired = 2.8 * sd_pct_paired, floor_unpaired = 2.8 * sd_pct_unpaired)
tab <- fl %>% filter(n %in% c(20, 40, 200, 1000), L %in% c(3, 10, 100, 1000, 10000)) %>%
  select(metric, n, L, cv_single_pct, sd_pct_paired, sd_pct_unpaired, floor_paired, floor_unpaired) %>%
  mutate(across(where(is.numeric), ~ round(., 1)))
write.csv(tab, file.path(NGL, "tmp", "sampling_variance_floors.csv"), row.names = FALSE)
cat("--- SD of % change at Shaw's medians (n = 40, L = 10), Ne = 2000, t = 2 ---\n")
print(as.data.frame(fl %>% filter(n == 40, L == 10) %>% select(metric, cv_single_pct, sd_pct_paired, sd_pct_unpaired, floor_paired, floor_unpaired) %>% mutate(across(where(is.numeric), ~ round(., 1)))))
cat("--- loci needed for a 6% floor (paired / unpaired), n = 40: interpolate on log L ---\n")
for (mm in levels(main$metric)) {
  d <- fl %>% filter(n == 40, metric == mm) %>% arrange(L)
  for (col in c("floor_paired", "floor_unpaired")) {
    y <- log(d[[col]]); x <- log(d$L)
    Lneed <- if (min(d[[col]]) <= 6) exp(approx(y, x, xout = log(6))$y) else NA
    cat(sprintf("  %-38s %-15s L for 6%% floor: %s\n", mm, col, ifelse(is.na(Lneed), "> grid", format(round(Lneed), big.mark = ","))))
  }
}
cat("--- n-saturation: SD paired at L = 10 vs n ---\n")
print(as.data.frame(fl %>% filter(L == 10) %>% select(metric, n, sd_pct_paired, sd_pct_unpaired) %>% mutate(across(where(is.numeric), ~ round(., 1))) %>% pivot_wider(names_from = n, values_from = c(sd_pct_paired, sd_pct_unpaired))))
cat("--- sensitivity (Ne, t) at n = 40, L = 10 ---\n")
print(as.data.frame(s %>% filter(n == 40, L == 10) %>% select(Ne, t, metric, sd_pct_paired, sd_pct_unpaired) %>% mutate(across(where(is.numeric), ~ round(., 1)))))
