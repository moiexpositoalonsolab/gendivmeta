# analysis-inversion-fix.R  (agent E1, 2026-10-25)
# Recompute scenario 1a/1b drift-inversion bottleneck sizes with the corrected
# function (G_inv_drift_population_loss_fixed) vs the original (buggy, X/100 twice).
# Run from gendivmeta/:  /usr/local/bin/Rscript analysis-inversion-fix.R
suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(cowplot); library(latex2exp); library(showtext)
})
showtext_auto()
font_add(family = "Times New Roman", regular = "/System/Library/Fonts/Supplemental/Times New Roman.ttf",
         italic = "/System/Library/Fonts/Supplemental/Times New Roman Italic.ttf")
DEBUG <- FALSE
source("functions-gendivmeta.R")              # original (buggy) G_inv_drift_population_loss
source("functions-gendivmeta-fix-inversion.R") # corrected
set.seed(20261024)

d <- read.csv("tmp/dfpici.csv")
stopifnot(nrow(d) == 916)
# significance check: pvalue_color must equal Bonferroni z-test with SE = sqrt(HedgesG.err) (DECISIONS G1)
p <- 2 * (1 - pnorm(abs(d$HedgesG / sqrt(d$HedgesG.err))))
sig <- ifelse(p < 0.05 / nrow(d), sign(d$HedgesG), 0)
stopifnot(all(sig == d$pvalue_color))
stopifnot(sum(d$pvalue_color == -1) == 14)

dsub <- d[d$SE.Percent.Change < 5, ]   # exactly as Rmd BIG_SUBSET (6 NA rows become all-NA rows)

old_N <- function(dat, t) G_inv_drift_population_loss(dat, t)$Pop.Bottleneck
new_N <- function(dat, t) G_inv_drift_population_loss_fixed(dat, t)$Pop.Bottleneck

# ---- per-observation table (all 916 rows) ----
tab <- d %>% transmute(row = X, Binomen.rotl, PaperID, Percent.Change, Gen.interval,
                       SE.Percent.Change, HedgesG, HedgesG.err, pvalue_color,
                       SE_lt5 = SE.Percent.Change < 5,
                       t_round_plus1 = round(Gen.interval + 1))
tab$N1_old_t      <- old_N(d, d$Gen.interval)
tab$N1_new_t      <- new_N(d, d$Gen.interval)
tab$N1_old_tplus1 <- old_N(d, round(d$Gen.interval + 1))
tab$N1_new_tplus1 <- new_N(d, round(d$Gen.interval + 1))
# increases / zero change -> no finite bottleneck
for (v in grep("^N1_", names(tab), value = TRUE)) tab[[v]][tab$Percent.Change >= 0 | is.na(tab$Percent.Change)] <- NA
write.csv(tab, "tmp/inversion_fixed.csv", row.names = FALSE)

# ---- summaries ----
summ <- function(x) { x <- x[is.finite(x)]
  data.frame(n = length(x), median = median(x), q25 = quantile(x, .25), q75 = quantile(x, .75),
             min = min(x), max = max(x), row.names = NULL) }
sets <- list(
  sig14         = tab$pvalue_color == -1,
  sig_SE5_11    = tab$pvalue_color == -1 & tab$SE_lt5 %in% TRUE,
  all_declines  = tab$Percent.Change < 0 & !is.na(tab$Percent.Change),
  all_declines_tpos = tab$Percent.Change < 0 & !is.na(tab$Percent.Change) & tab$Gen.interval > 0)
out <- list()
for (s in names(sets)) for (v in c("N1_old_t","N1_new_t","N1_old_tplus1","N1_new_tplus1")) {
  out[[paste(s, v)]] <- cbind(set = s, quantity = v, summ(tab[[v]][sets[[s]]]))
}
S <- do.call(rbind, out)
write.csv(S, "tmp/inversion_fixed_summary.csv", row.names = FALSE)
print(S, digits = 4)
cat("\nDeclines with Gen.interval == 0 (t=0 -> N1 = 0.5 by construction):",
    sum(sets$all_declines & tab$Gen.interval == 0), "\n")

# ---- pooled -1.4% ----
pool <- data.frame(t = c(1, 2, 5, 10, 20))
pool$N1_new <- new_N(data.frame(Percent.Change = rep(-1.4, nrow(pool))), pool$t)
pool$N1_old <- old_N(data.frame(Percent.Change = rep(-1.4, nrow(pool))), pool$t)
print(pool)
write.csv(pool, "tmp/inversion_fixed_pooled.csv", row.names = FALSE)

# ---- scenario 1a re-derivation (Fig. S24) ----
r1a_old <- G_inv_drift_population_loss(dsub, rep(1, nrow(dsub)))           # what the Rmd knits (no noise)
r1a_new <- G_inv_drift_population_loss_fixed(dsub, rep(1, nrow(dsub)))
r1a_imm <- G_inv_immediate_population_loss_panmictic(dsub)                # N = 1/(X+1e-4) (overwritten in Rmd)
k <- dsub$pvalue_color == -1 & !is.na(dsub$pvalue_color)
cat("\nScenario 1a no-noise, 11 SE<5 sig declines: OLD (knitted) "); print(summ(r1a_old$Pop.Bottleneck[k]))
cat("Scenario 1a no-noise FIXED 1/(2X): "); print(summ(r1a_new$Pop.Bottleneck[k]))
cat("Scenario 1a immediate fn 1/(X+1e-4): "); print(summ(r1a_imm$Pop.Bottleneck[k]))
k14 <- d$pvalue_color == -1
cat("Scenario 1a FIXED, all 14 sig declines: "); print(summ(new_N(d, rep(1, 916))[k14]))
ds1a <- wrapper_model(d, 100, "Pop.Bottleneck", G_inv_immediate_population_loss_panmictic)
v <- ds1a$Pop.Bottleneck[ds1a$pvalue_color == -1 & ds1a$Pop.Bottleneck != 10000]
cat("Scenario 1a noise panel as knitted (immediate fn, dfpici, SD-resampling): "); print(summ(v))
cat("  ... same in individuals 1/(2X) (= half): "); print(summ(v / 2))

# ---- scenario 1b noise (Rmd uses round(Gen.interval) in the noise panel) ----
ds_old <- wrapper_model(dsub, 100, "Pop.Bottleneck", G_inv_drift_population_loss, round(dsub$Gen.interval))
set.seed(20261024)
ds_new <- wrapper_model(dsub, 100, "Pop.Bottleneck", G_inv_drift_population_loss_fixed, round(dsub$Gen.interval))
ds_new$Gen.interval <- rep(dsub$Gen.interval, 100)
cat("\nScenario 1b noise OLD: "); print(summ(ds_old$Pop.Bottleneck[ds_old$pvalue_color == -1]))
cat("Scenario 1b noise NEW: "); print(summ(ds_new$Pop.Bottleneck[ds_new$pvalue_color == -1]))
cat("  NEW unbounded (Inf) fraction among sig-decline draws:",
    mean(!is.finite(ds_new$Pop.Bottleneck[ds_new$pvalue_color == -1 & !is.na(ds_new$pvalue_color)])), "\n")

# ---- M drift inversion: unit check (not affected) ----
mt <- M_inv_drift_population_loss(data.frame(Percent.Change = c(-1, -5, -10), Gen.interval = c(10, 10, 10)), 10000)
cat("\nM drift inversion (N0=1e4, t=10) for -1,-5,-10%: ", mt$Pop.Bottleneck, "\n")

# ---- figures ----
xbreaks <- -6:0
xscale <- scale_x_continuous(breaks = xbreaks, limits = c(-6, 0.5),
                             labels = TeX(sprintf("$10^{%d}$", abs(xbreaks))))
prep <- function(dat, N, gen) {
  r <- data.frame(Percent.Change = pmin(dat$Percent.Change, 0), Pop.Bottleneck = N,
                  Gen.interval = pmin(gen, 100), pvalue_color = dat$pvalue_color,
                  Binomen.rotl = dat$Binomen.rotl)
  r$Pop.Bottleneck[!is.finite(r$Pop.Bottleneck) | r$Pop.Bottleneck > 1e6] <- 1e6
  r %>% filter(!is.na(pvalue_color)) %>% arrange(abs(pvalue_color))
}
base_plot <- function(r, ycol = "Percent.Change", brk = c(1, 25, 50, 75)) {
  ggplot(r) +
    geom_point(aes(y = .data[[ycol]], x = -log10(Pop.Bottleneck), size = Gen.interval,
                   color = factor(pvalue_color)), alpha = 0.5, shape = 16) +
    scale_color_manual("Trend", values = c(`-1` = "red", `0` = "grey", `1` = "navy")) +
    xlab("Population with drift (N)") + ylab("Percent diversity change (π%)") +
    scale_size_continuous("Generations", range = c(0.5, 4), breaks = brk) +
    xscale + ylim(-100, 0) + theme_minimal(base_family = "Times New Roman")
}
r1b <- prep(dsub, new_N(dsub, round(dsub$Gen.interval + 1)), round(dsub$Gen.interval + 1))
p1 <- base_plot(r1b)
rs <- ds_new %>% mutate(Pop.Bottleneck = ifelse(!is.finite(Pop.Bottleneck) | Pop.Bottleneck > 1e6, 1e6, Pop.Bottleneck),
                        Gen.interval = pmin(Gen.interval, 100)) %>%
  filter(!is.na(pvalue_color)) %>% arrange(abs(pvalue_color))
p2 <- base_plot(rs, "Percent.Change.original")
g <- plot_grid(p1, p2)
ggsave("figs/scenario1b_bottleneck_fixed.pdf", g, width = 8.8, height = 4)
showtext_opts(dpi = 200); ggsave("figs/scenario1b_bottleneck_fixed.png", g, width = 8.8, height = 4, dpi = 200, bg = "white"); showtext_opts(dpi = 96)

# Fig. 2a equivalent: all 916 clean rows (not only SE<5), t = Gen.interval as observed
# (caption: "number of generations assigned to each species temporal dataset ... is used"); sig declines labelled
tt <- pmax(d$Gen.interval, 0)
r2 <- prep(d, new_N(d, ifelse(tt > 0, tt, NA)), d$Gen.interval)
r2 <- r2[!is.na(r2$Pop.Bottleneck), ]
lab <- r2 %>% filter(pvalue_color == -1) %>% group_by(Binomen.rotl) %>% slice_min(Percent.Change, n = 1)
p2a <- base_plot(r2, brk = c(1, 50, 100)) +
  ggrepel::geom_text_repel(data = lab, aes(y = Percent.Change, x = -log10(Pop.Bottleneck), label = Binomen.rotl),
                           color = "red", family = "Times New Roman", fontface = "italic", size = 3,
                           max.overlaps = 50, min.segment.length = 0) +
  ggtitle("single population bottleneck and drift")
ggsave("figs/fig2a_bottleneck_fixed.pdf", p2a, width = 5, height = 4.5)
showtext_opts(dpi = 200); ggsave("figs/fig2a_bottleneck_fixed.png", p2a, width = 5, height = 4.5, dpi = 200, bg = "white"); showtext_opts(dpi = 96)

# Fig. S24 (scenario 1a) no-noise panel, corrected
r1a <- prep(dsub, new_N(dsub, rep(1, nrow(dsub))), rep(1, nrow(dsub)))
p1a <- ggplot(r1a) + geom_jitter(aes(y = Percent.Change, x = -log10(Pop.Bottleneck), color = factor(pvalue_color)),
                                 height = 1, width = 0.1, alpha = 0.5, shape = 16) +
  scale_color_manual("Trend", values = c(`-1` = "red", `0` = "grey", `1` = "navy")) +
  xlab("Population immediate bottleneck (N)") + ylab("Percent diversity change (π%)") +
  xscale + ylim(-100, 0) + theme_minimal(base_family = "Times New Roman")
ggsave("figs/scenario1a_pi_nonoise_fixed.pdf", p1a, width = 4, height = 4)
showtext_opts(dpi = 200); ggsave("figs/scenario1a_pi_nonoise_fixed.png", p1a, width = 4, height = 4, dpi = 200, bg = "white"); showtext_opts(dpi = 96)
cat("done\n")
