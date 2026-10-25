## 17_allele_time_dependence.R — time dependence of expected losses after a contraction (Q3b, 2026-10-25)
## Wright–Fisher forward simulation, infinite-alleles model. Equilibrium spectrum at N0 = 10,000 drawn from the
## Poisson–Dirichlet(theta) (GEM stick-breaking) distribution, which is the stationary allele-frequency
## distribution of the infinite-alleles model (theta = 4 N0 mu); theta chosen so that He_eq = theta/(1+theta) = 0.6
## (median He in the data). Contraction N0 -> N1 in {100, 1000, 10000} (10000 = no contraction) at generation 0,
## then t = 1..50 generations of drift with mutation mu = theta/(4 N0). Tracked per generation (population values):
##   K_pop : number of alleles present in the population
##   AR_r  : rarefied allelic richness for a sample of n_r = 20 individuals (40 gene copies; AR.N median in the data),
##           exact hypergeometric rarefaction sum_i [1 - choose(2N1 - c_i, 40)/choose(2N1, 40)]
##   He    : expected heterozygosity 1 - sum p_i^2
## Losses are expressed as % of the pre-contraction (N0 equilibrium) value. Run from nullgeneticloss/:
##   Rscript R/17_allele_time_dependence.R   -> tmp/allele_time_dependence.csv, tmp/allele_time_dependence_fit.csv,
##                                             figs/allele_time_dependence.pdf/.png
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(tidyr)})
set.seed(20261025)
N0 <- 10000; THETA <- 1.5; MU <- THETA/(4*N0); T_MAX <- 50; N_R <- 40; REPS <- 300
N1_grid <- c(100, 1000, 10000)

gem_spectrum <- function(theta, eps = 1e-7) {   # Poisson-Dirichlet(theta) frequencies by stick-breaking
  p <- numeric(0); rem <- 1
  while (rem > eps) { b <- rbeta(1, 1, theta); p <- c(p, rem*b); rem <- rem*(1-b) }
  p / sum(p)
}
rarefy <- function(counts, M, n) {               # expected alleles in a sample of n gene copies from M copies
  cnt <- counts[counts > 0]
  sum(1 - exp(lchoose(M - cnt, n) - lchoose(M, n)))
}
sim_locus <- function(N1) {
  p0 <- gem_spectrum(THETA)
  pop0 <- as.vector(rmultinom(1, 2*N0, p0))                        # equilibrium population at N0
  ref <- c(K = sum(pop0 > 0), AR = rarefy(pop0, 2*N0, N_R), He = 1 - sum((pop0/(2*N0))^2))
  counts <- as.vector(rmultinom(1, 2*N1, pop0/(2*N0)))              # contraction (sampling 2N1 copies)
  out <- matrix(NA_real_, T_MAX + 1, 3, dimnames = list(NULL, c("K", "AR", "He")))
  out[1, ] <- c(sum(counts > 0), rarefy(counts, 2*N1, N_R), 1 - sum((counts/(2*N1))^2))   # t = 0 (post-contraction)
  for (t in 1:T_MAX) {
    counts <- as.vector(rmultinom(1, 2*N1, counts/sum(counts)))
    m <- rbinom(1, 2*N1, MU)                                         # new mutations replace random copies
    if (m > 0) { lose <- as.vector(rmultinom(1, m, counts/sum(counts))); counts <- pmax(counts - lose, 0); counts <- c(counts, rep(1, m)) }
    out[t + 1, ] <- c(sum(counts > 0), rarefy(counts, 2*N1, N_R), 1 - sum((counts/(2*N1))^2))
  }
  data.frame(N1 = N1, t = 0:T_MAX, K_loss = 100*(ref["K"] - out[, "K"])/ref["K"],
             AR_loss = 100*(ref["AR"] - out[, "AR"])/ref["AR"], He_loss = 100*(ref["He"] - out[, "He"])/ref["He"])
}
res <- do.call(rbind, lapply(N1_grid, function(N1) {
  r <- do.call(rbind, replicate(REPS, sim_locus(N1), simplify = FALSE))
  r %>% group_by(N1, t) %>% summarise(across(c(K_loss, AR_loss, He_loss), list(mean = mean, sd = sd)), .groups = "drop")
}))
write.csv(res, "tmp/allele_time_dependence.csv", row.names = FALSE)

## fits over t = 1..50 (drift phase): loss(t) vs t and vs log(t); also loss relative to t = 0 (removing the immediate contraction effect)
r2 <- function(y, x) if (sd(y) == 0) NA_real_ else summary(lm(y ~ x))$r.squared
fit <- res %>% filter(t >= 1) %>% group_by(N1) %>% group_modify(function(a, k) {
  base <- res %>% filter(N1 == k$N1, t == 0)
  tibble(metric = c("He", "K (alleles in population)", "AR rarefied (20 ind.)"),
         loss_t0 = c(base$He_loss_mean, base$K_loss_mean, base$AR_loss_mean),
         loss_t1 = c(a$He_loss_mean[a$t==1], a$K_loss_mean[a$t==1], a$AR_loss_mean[a$t==1]),
         loss_t10 = c(a$He_loss_mean[a$t==10], a$K_loss_mean[a$t==10], a$AR_loss_mean[a$t==10]),
         loss_t50 = c(a$He_loss_mean[a$t==50], a$K_loss_mean[a$t==50], a$AR_loss_mean[a$t==50]),
         R2_lin_t = c(r2(a$He_loss_mean, a$t), r2(a$K_loss_mean, a$t), r2(a$AR_loss_mean, a$t)),
         R2_log_t = c(r2(a$He_loss_mean, log(a$t)), r2(a$K_loss_mean, log(a$t)), r2(a$AR_loss_mean, log(a$t))),
         R2_lin_t_from0 = c(r2(a$He_loss_mean - base$He_loss_mean, a$t), r2(a$K_loss_mean - base$K_loss_mean, a$t), r2(a$AR_loss_mean - base$AR_loss_mean, a$t)),
         R2_log_t_from0 = c(r2(a$He_loss_mean - base$He_loss_mean, log(a$t)), r2(a$K_loss_mean - base$K_loss_mean, log(a$t)), r2(a$AR_loss_mean - base$AR_loss_mean, log(a$t))))
}) %>% ungroup()
write.csv(fit, "tmp/allele_time_dependence_fit.csv", row.names = FALSE)
print(as.data.frame(fit), digits = 3)

long <- res %>% filter(t >= 1) %>%
  pivot_longer(c(K_loss_mean, AR_loss_mean, He_loss_mean), names_to = "metric", values_to = "loss") %>%
  mutate(metric = recode(metric, K_loss_mean = "Alleles in population", AR_loss_mean = "Rarefied allelic richness (20 ind.)", He_loss_mean = "Heterozygosity"),
         N1 = factor(N1, labels = c("N1 = 100", "N1 = 1,000", "N1 = 10,000 (stable)")))
p <- ggplot(long, aes(t, loss, colour = N1)) + geom_line(linewidth = 0.8) +
  facet_wrap(~ metric, scales = "free_y") + scale_x_log10(breaks = c(1, 2, 5, 10, 20, 50)) +
  labs(x = "Generations after the contraction (log scale)", y = "Expected loss (% of pre-contraction value)", colour = NULL) +
  theme_minimal(base_family = "serif") + theme(legend.position = "bottom")
ggsave("figs/allele_time_dependence.pdf", p, width = 9, height = 3.6)
ggsave("figs/allele_time_dependence.png", p, width = 9, height = 3.6, dpi = 200)
cat("done\n")
