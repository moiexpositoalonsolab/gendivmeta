## model-mcmc-logt-fig.R — Fig. S (pct_vs_loggen): binned mean % change vs generations (log scale) with the log2(t) and linear-t model fits from model-mcmc-logt.R. Run from gendivmeta/ after model-mcmc-logt.R.
suppressPackageStartupMessages(library(ggplot2))
## paths relative to gendivmeta/
binned <- read.csv("tmp/logt_binned_means.csv"); pred <- read.csv("tmp/logt_predictions.csv")
lab_set <- c(piHe = "pi / He (clean)", ARA = "AR / A (clean)")
binned$set_lab <- lab_set[binned$set]; pred$set_lab <- lab_set[pred$set]
pred$model <- factor(pred$model, levels = c("log_gen", "lin_gen_M"), labels = c("log2(t) model", "linear-t model"))
p <- ggplot() + geom_hline(yintercept = 0, colour = "grey60") +
  geom_errorbar(data = binned, aes(x = t_mid, ymin = lo, ymax = hi), width = 0.05, colour = "grey30") +
  geom_point(data = binned, aes(x = t_mid, y = mean, size = n), colour = "grey30") +
  geom_line(data = pred, aes(x = t, y = fit, colour = model, linetype = model), linewidth = 0.8) +
  scale_x_log10(breaks = c(0.5, 1, 2, 5, 10, 20, 50)) + scale_colour_manual(values = c("navy", "firebrick")) +
  facet_wrap(~ set_lab) + coord_cartesian(ylim = c(-12, 8)) +
  labs(x = "Generations between samples (log scale)", y = "Mean percent change in diversity", colour = NULL, linetype = NULL, size = "n") +
  theme_minimal(base_family = "serif") + theme(legend.position = "bottom")
ggsave("figs/pct_vs_loggen.pdf", p, width = 8, height = 4.2)
ggsave("figs/pct_vs_loggen.png", p, width = 8, height = 4.2, dpi = 200)
cat("figure ok\n")
