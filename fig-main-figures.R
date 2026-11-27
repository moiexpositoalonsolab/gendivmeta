## fig-main-figures.R  (2026-11-23; Fig. 1 made more compact 2026-11-27)
## Main-text Fig. 1 and Fig. 2 drawn by one script from the cached clean pi/He table (tmp/dfpici_locise.csv), the log-ratio
## model outputs (tmp/b3_lnRR_strata_interval_locise.csv) and the sign-randomised null of the pooled change (nullgeneticloss/tmp/realistic_null.csv, realistic_null_strata.csv).
## The look follows the author's Illustrator versions (navy / grey / red; labels inside the panels instead of
## legends; organism silhouettes). Change in diversity is drawn on the log-response-ratio axis, ln(pi_present / pi_past), with
## percent tick labels, so a halving and a doubling sit at the same distance from zero.
## Silhouettes: figs/silhouettes/*.png from PhyloPic (licences and credits in figs/silhouettes/ATTRIBUTION.tsv).
## Outputs: figs/fig1_main.{pdf,png}, figs/fig2_main.{pdf,png}.   Run from the repository root:  Rscript fig-main-figures.R
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(dplyr); library(grid) })
if (!file.exists("functions-gendivmeta.R")) setwd(here::here())
## measure text on a device that knows the system fonts (the default pdf device of Rscript cannot load Times New Roman)
## figure sizes in inches (FIGH1 changes the height of Fig. 1)
W <- 7.2; H1 <- as.numeric(Sys.getenv("FIGH1", "5.2")); H2 <- 4.0
options(device = function(...) ragg::agg_png(filename = tempfile(fileext = ".png"), width = W, height = H1, units = "in", res = 100))

## typeface: any font installed on the system; set FIGFONT to try another (e.g. FIGFONT="Avenir Next" Rscript fig-main-figures.R). FIGOUT changes the output stem.
FAM <- Sys.getenv("FIGFONT", "Avenir Next"); BASE <- 9; OUT <- Sys.getenv("FIGOUT", "figs/fig")
col_dec <- "#E8262B"; col_inc <- "#27307F"; col_ns <- "grey70"; col_pool <- "#4DA63A"; col_med <- "#6B4FA0"
MINUS <- "−"
pc  <- function(p) log(1 + p / 100)                                   # percent -> log ratio
lab_pct <- function(p, d = 0) ifelse(abs(p) < 1e-9, "0%", paste0(ifelse(p > 0, "+", MINUS), formatC(abs(p), format = "f", digits = d), "%"))
tx <- function(...) annotate("text", ..., family = FAM)               # text annotation in the figure font
tl <- function(...) annotate("label", ..., family = FAM, fill = scales::alpha("white", 0.8), border.colour = NA, label.padding = unit(1.2, "pt"))  # same, on a white patch

d   <- read.csv("tmp/dfpici_locise.csv", check.names = TRUE, stringsAsFactors = FALSE)
lr  <- read.csv("tmp/b3_lnRR_strata_interval_locise.csv", stringsAsFactors = FALSE)
## null for the pooled change: each paper's log ratios with their sign assigned at random (nullgeneticloss/R/29, R/30). It carries the dispersion of the data
## and its clustering by paper; the simulated stable datasets (sampling noise only) give a range about half as wide and are not drawn.
rnc <- c("null", "set", "estimator", "null_q025", "null_q975")
nul <- rbind(read.csv("nullgeneticloss/tmp/realistic_null.csv", stringsAsFactors = FALSE)[, rnc], read.csv("nullgeneticloss/tmp/realistic_null_strata.csv", stringsAsFactors = FALSE)[, rnc])
nul <- nul[startsWith(nul$null, "A") & nul$estimator == "MCMCglmm", ]
lrr <- function(key) lr[grepl(key, lr$label, fixed = TRUE), ][1, ]

d$y  <- d$Log.Change
d$lo <- ifelse(is.finite(d$SE.Log.Change), d$y - 1.96 * d$SE.Log.Change, d$y)
d$hi <- ifelse(is.finite(d$SE.Log.Change), d$y + 1.96 * d$SE.Log.Change, d$y)
d$trend <- factor(d$pvalue_color, levels = c(0, 1, -1), labels = c("ns", "inc", "dec"))
d <- d[order(d$trend), ]                                              # grey first, colours on top
cols <- c(ns = col_ns, inc = col_inc, dec = col_dec)
n_inc <- sum(d$trend == "inc"); n_dec <- sum(d$trend == "dec"); n_ns <- sum(d$trend == "ns")
pooled <- lrr("primary")

th <- theme_minimal(base_family = FAM, base_size = BASE) +
  theme(panel.grid = element_blank(), axis.ticks = element_line(colour = "grey55", linewidth = 0.25), axis.ticks.length = unit(2, "pt"),
        axis.text = element_text(colour = "black", size = BASE), axis.title = element_text(size = BASE + 0.5), legend.position = "none",
        plot.tag = element_text(face = "bold", size = BASE + 4), plot.tag.position = c(0.005, 0.995), plot.margin = margin(5, 7, 3, 5))
th1 <- th + theme(axis.title.y = element_text(angle = 90, margin = margin(r = 2.25, l = 10)))   # Fig. 1: the y title leaves the far-left column to the panel letter
ns  <- function(.x) subset(.x, trend == "ns"); sig <- function(.x) subset(.x, trend != "ns")
cloud <- function() list(                                             # grey cloud with thin intervals, coloured significant points on top
  geom_linerange(data = ns, aes(ymin = lo, ymax = hi), linewidth = 0.15, alpha = 0.22),
  geom_point(data = ns, size = 0.75, alpha = 0.35, shape = 16),
  geom_linerange(data = sig, aes(ymin = lo, ymax = hi), linewidth = 0.4, alpha = 0.75),
  geom_point(data = sig, size = 1.8, alpha = 0.9, shape = 16),
  scale_colour_manual(values = cols))
ylab_change <- expression("Genetic diversity change (" * pi * "%, log-ratio scale)")   # Greek pi from the symbol font: the same in every typeface

## ---------------------------------------------------------------- Fig. 1a: change against significance ----
d$x <- pmin(-log10(d$pvalue + 1e-17), 17); bonf <- -log10(0.05 / nrow(d))
ya <- pc(c(-80, 620)); xa <- c(-0.35, 17.7); bra <- c(-75, -50, -25, 0, 100 / 3, 100, 300)
pa <- ggplot(d, aes(x, y, colour = trend)) +
  geom_hline(yintercept = pc(c(-50, 100)), colour = "grey82", linewidth = 0.25, linetype = "22") +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
  geom_vline(xintercept = bonf, colour = "grey75", linewidth = 0.25, linetype = "22") +
  cloud() +
  tl(x = 12.4, y = pc(100), label = "doubling", size = 2.6, colour = "grey40", fontface = "italic") +
  tl(x = 12.4, y = pc(-50), label = "halving", size = 2.6, colour = "grey40", fontface = "italic") +
  tx(x = bonf + 0.2, y = ya[1] + 0.03, label = "Bonferroni threshold", hjust = 0, vjust = 0, size = 2.6, colour = "grey40", fontface = "italic") +
  tx(x = 8.8, y = pc(430), label = paste(n_inc, "increases"), hjust = 0, size = 3.4, colour = col_inc) +
  tx(x = 8.8, y = pc(330), label = paste(n_ns, "not significant"), hjust = 0, size = 3.4, colour = "grey45") +
  tx(x = 8.8, y = pc(250), label = paste(n_dec, "declines"), hjust = 0, size = 3.4, colour = col_dec) +
  scale_y_continuous(breaks = pc(bra), labels = lab_pct(bra)) +
  scale_x_continuous(breaks = c(0, 5, 10, 15, 17), labels = c("0", "5", "10", "15", "≥17")) +
  coord_cartesian(xlim = xa, ylim = ya, expand = FALSE) +
  labs(x = expression("Significance (" * -log[10] ~ italic(P) * ")"), y = ylab_change) + th1
ph <- ggplot(d, aes(x)) + geom_histogram(binwidth = 0.5, boundary = 0, fill = "grey70") +
  tx(x = 1.5, y = 420, label = "number of observations", hjust = 0, size = 2.6, colour = "grey40", fontface = "italic") +
  scale_y_continuous(breaks = c(0, 400)) + coord_cartesian(xlim = xa, expand = FALSE) + labs(tag = "a") + th1 +
  theme(axis.title.x = element_blank(), axis.title.y = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(), plot.margin = margin(5, 7, 0, 5))

## ---------------------------------------------------------------- Fig. 1b: change against Shaw's g ----
yb <- pc(c(-70, 100 * (1 / 0.3 - 1))); brb <- c(-50, -25, 0, 100 / 3, 100); gl <- 2.6
pb <- ggplot(d, aes(HedgesG, y, colour = trend)) +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) + geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.3) +
  geom_segment(data = ns, aes(x = HedgesG - 1.96 * HedgesG.se, xend = HedgesG + 1.96 * HedgesG.se, yend = y), linewidth = 0.15, alpha = 0.22) +
  geom_segment(data = sig, aes(x = HedgesG - 1.96 * HedgesG.se, xend = HedgesG + 1.96 * HedgesG.se, yend = y), linewidth = 0.4, alpha = 0.75) +
  cloud() +
  geom_vline(xintercept = -0.11, colour = col_pool, linewidth = 0.45) + geom_hline(yintercept = pooled$raw_center, colour = col_pool, linewidth = 0.45) +
  tl(x = -0.22, y = yb[2] - 0.04, label = paste0("Shaw's g = ", MINUS, "0.11"), hjust = 1, vjust = 1, size = 3, colour = col_pool, fontface = "italic") +
  tl(x = gl - 0.08, y = pooled$raw_center - 0.05, label = paste0("pooled ", lab_pct(pooled$center_pct, 1)), hjust = 1, vjust = 1, size = 3, colour = col_pool, fontface = "italic") +
  scale_y_continuous(breaks = pc(brb), labels = lab_pct(brb)) +
  scale_x_continuous(breaks = -2:2, labels = c(paste0(MINUS, 2:1), "0", "+1", "+2")) +
  coord_cartesian(xlim = c(-gl, gl), ylim = yb, expand = FALSE) +
  labs(x = "Hedges' g (effect size in Shaw et al.)", y = "Diversity change", tag = "b") + th1

## ---------------------------------------------------------------- Fig. 1c: change against time between samples ----
d$t <- pmax(d$Gen.interval, 0.1); med <- median(d$Gen.interval, na.rm = TRUE); lg <- lrr("log_gen:")
fitc <- data.frame(t = 10^seq(-1, log10(260), length.out = 120)); fitc$y <- lg$raw_center + lg$slope * log2(fitc$t / 2)
pcn <- ggplot(d, aes(t, y, colour = trend)) +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
  geom_vline(xintercept = med, colour = col_med, linewidth = 0.3, linetype = "22") +
  cloud() +
  geom_line(data = fitc, aes(t, y), inherit.aes = FALSE, colour = col_pool, linewidth = 0.6) +
  tl(x = med * 1.25, y = yb[1] + 0.04, label = paste0("median ", round(med), " generations"), hjust = 0, vjust = 0, size = 3, colour = col_med, fontface = "italic") +
  tl(x = 250, y = yb[2] - 0.04, label = paste0(lab_pct(100 * (exp(lg$slope) - 1), 1), " per doubling"), hjust = 1, vjust = 1, size = 3, colour = col_pool, fontface = "italic") +
  scale_y_continuous(breaks = pc(brb), labels = lab_pct(brb)) +
  scale_x_log10(breaks = c(0.1, 1, 10, 100), labels = c("≤0.1", "1", "10", "100")) +
  coord_cartesian(xlim = c(0.085, 280), ylim = yb, expand = FALSE) +
  labs(x = "Time between samples (generations)", y = "Diversity change", tag = "c") + th1

## ---------------------------------------------------------------- Fig. 1d: pooled change by time stratum against the no-change null ----
st <- data.frame(lab = c("all", "≤1", "1–2", "2–10", ">10"), key = c("primary", "<=1 gen", "1-2 gen", "2-10 gen", ">10 gen"), stringsAsFactors = FALSE)
st <- cbind(st, do.call(rbind, lapply(st$key, function(k) { r <- lrr(k); data.frame(pct = r$center_pct, est = pc(r$center_pct), lo = pc(r$lo_pct), hi = pc(r$hi_pct), n = r$n) })))
st$lab <- factor(st$lab, levels = st$lab); st$sigd <- st$hi < 0; brd <- c(-6, -3, 0, 3); yd <- pc(c(-10.2, 5.9))
st$set <- c("all", "<=1 gen", "1-2 gen", "2-10 gen", ">10 gen"); st$nlo <- pc(nul$null_q025[match(st$set, nul$set)]); st$nhi <- pc(nul$null_q975[match(st$set, nul$set)]); st$xi <- seq_len(nrow(st))
pd <- ggplot(st, aes(lab, est)) +
  geom_rect(aes(xmin = xi - 0.34, xmax = xi + 0.34, ymin = nlo, ymax = nhi), fill = "grey87", inherit.aes = FALSE) +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
  geom_vline(xintercept = 1.5, colour = "grey75", linewidth = 0.25, linetype = "22") +
  geom_linerange(aes(ymin = lo, ymax = hi, colour = sigd), linewidth = 0.6) + geom_point(aes(colour = sigd), size = 2.2, shape = 16) +
  geom_text(aes(y = lo - 0.004, label = lab_pct(pct, 1), colour = sigd), vjust = 1, size = 2.9, family = FAM) +
  geom_text(aes(y = yd[1] + 0.003, label = paste0("n = ", n)), vjust = 0, size = 2.4, colour = "grey45", family = FAM) +
  tx(x = 5.5, y = yd[2] - 0.006, label = "grey: range expected with no change", hjust = 1, vjust = 1, size = 2.6, colour = "grey40", fontface = "italic") +
  scale_colour_manual(values = c(`TRUE` = col_dec, `FALSE` = "grey35")) +
  scale_x_discrete(expand = expansion(add = 0.55)) +
  scale_y_continuous(breaks = pc(brd), labels = lab_pct(brd), expand = c(0, 0)) + coord_cartesian(ylim = yd) +
  labs(x = "Time between samples (generations)", y = "Pooled change", tag = "d") + th1

left  <- ph / pa + plot_layout(heights = c(1, 10))
right <- pb / pcn / pd + plot_layout(heights = c(1, 1, 0.9))
fig1  <- (wrap_elements(full = left) | wrap_elements(full = right)) + plot_layout(widths = c(1.22, 1))

## ---------------------------------------------------------------- Fig. 2a: effective size implied by each decline ----
d$tg <- pmax(d$Gen.interval, 0.1); X <- -d$Percent.Change / 100
d$N1 <- ifelse(X > 0, 1 / (2 * (1 - (1 - X)^(1 / d$tg))), NA)         # mutation-free drift inversion, as G_inv_drift_population_loss()
dd <- d[is.finite(d$N1), ]; dd$N1 <- pmin(dd$N1, 1e6); dd$xN <- -log10(dd$N1); dd$gen <- pmin(dd$tg, 100)
s14 <- dd[dd$trend == "dec", ]; med_n <- median(s14$Early.Sample.N, na.rm = TRUE)
cat(sprintf("significant declines: %d; N1 range %.1f-%.0f, median %.0f; median individuals genotyped %.1f; N1 below sample size in %d\n",
            nrow(s14), min(s14$N1), max(s14$N1), median(s14$N1), med_n, sum(s14$N1 < s14$Early.Sample.N, na.rm = TRUE)))
x2 <- c(-6.45, 0.45); y2 <- pc(c(-80, 4)); br2 <- c(0, -25, -50, -75); name_x <- -2.55
iso <- do.call(rbind, lapply(c(1, 2, 10, 100), function(t) { N <- 10^seq(6.3, -0.28, length.out = 400); data.frame(t = t, xN = -log10(N), y = t * log(1 - 1 / (2 * N))) }))
iso <- iso[iso$y > y2[1], ]
isol <- data.frame(t = c(1, 2, 10, 100), y = pc(c(-66, -78, -78, -78)), hj = c(0, 1, 1, 1)); isol$xN <- -log10(1 / (2 * (1 - exp(isol$y / isol$t)))) + ifelse(isol$hj == 0, 0.07, -0.07)
isol$lab <- ifelse(isol$t == 100, "t = 100 generations", as.character(isol$t))
s14 <- s14[order(-s14$y), ]; s14$ylab <- seq(pc(-21), pc(-74), length.out = nrow(s14))   # one row per significant decline, in the order of the points
sil <- function(file, grey = 0.3) { a <- png::readPNG(file); al <- a[, , dim(a)[3]]; rasterGrob(as.raster(matrix(rgb(grey, grey, grey, al), nrow = nrow(al))), interpolate = TRUE) }
p2a <- ggplot(dd, aes(xN, y)) +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
  geom_line(data = iso, aes(group = t), colour = "grey75", linewidth = 0.3) +
  geom_text(data = isol, aes(label = lab, hjust = hj), colour = "grey45", size = 2.5, family = FAM, fontface = "italic") +
  geom_point(data = function(z) z[z$trend == "ns", ], aes(size = gen), colour = col_ns, alpha = 0.45, shape = 16) +
  geom_segment(data = s14, aes(x = name_x + 0.06, xend = xN, y = ylab, yend = y), colour = col_dec, alpha = 0.5, linewidth = 0.25) +
  geom_point(data = s14, aes(size = gen), colour = col_dec, alpha = 0.9, shape = 16) +
  geom_text(data = s14, aes(x = name_x, y = ylab, label = Binomen.rotl), colour = col_dec, family = FAM, fontface = "italic", size = 2.85, hjust = 1) +
  scale_size_continuous(range = c(0.5, 4.2), limits = c(0.1, 100)) +
  scale_x_continuous(breaks = -6:0, labels = c(expression(10^6), expression(10^5), expression(10^4), expression(10^3), expression(10^2), "10", "1")) +
  scale_y_continuous(breaks = pc(br2), labels = lab_pct(br2)) + coord_cartesian(xlim = x2, ylim = y2, expand = FALSE) +
  labs(x = expression("Effective size implied by drift, " * italic(N)[1]), y = ylab_change, tag = "a") + th +
  theme(panel.grid.major = element_line(colour = "grey93", linewidth = 0.25))
for (i in seq_len(nrow(s14))) { f <- file.path("figs/silhouettes", paste0(gsub(" ", "_", s14$Binomen.rotl[i]), ".png"))
  if (file.exists(f)) p2a <- p2a + annotation_custom(sil(f), xmin = -6.25, xmax = -5.6, ymin = s14$ylab[i] - 0.04, ymax = s14$ylab[i] + 0.04) }
gl2 <- data.frame(gen = c(1, 50, 100), xN = -5.9, y = pc(c(-4, -8.5, -14)))
p2a <- p2a + geom_point(data = gl2, aes(size = gen), colour = "grey45", shape = 16) +
  geom_text(data = gl2, aes(x = xN + 0.3, label = c("1 generation", "50", "100")), size = 2.6, colour = "grey35", family = FAM, hjust = 0)

## ---------------------------------------------------------------- Fig. 2b: effective size needed for a given loss ----
tt <- 10^seq(log10(0.07), 2, length.out = 200); pl <- abs(pooled$center_pct)
need <- do.call(rbind, lapply(c(pl, 5, 10), function(p) data.frame(loss = p, t = tt, N = 1 / (2 * (1 - (1 - p / 100)^(1 / tt))))))
need$kind <- ifelse(need$loss == pl, "pooled", "other")
needl <- need %>% group_by(loss) %>% slice_max(t, n = 1) %>% ungroup() %>% mutate(lab = ifelse(kind == "pooled", paste0(lab_pct(-loss, 1), " (pooled)"), lab_pct(-loss)))
s14$below <- s14$N1 < s14$Early.Sample.N
p2b <- ggplot(need, aes(t, N)) +
  geom_hline(yintercept = med_n, colour = "grey55", linewidth = 0.3, linetype = "22") +
  tx(x = 95, y = med_n * 0.86, label = paste0("median sample:\n", round(med_n), " individuals"), hjust = 1, vjust = 1, size = 2.6, colour = "grey40", fontface = "italic", lineheight = 0.9) +
  geom_line(aes(group = loss, colour = kind, linewidth = kind, linetype = factor(loss))) +
  geom_text(data = needl, aes(label = lab, colour = kind), hjust = 0, nudge_x = 0.04, size = 3, family = FAM) +
  geom_point(data = s14, aes(tg, N1), colour = col_dec, alpha = 0.9, size = 2, shape = 16) +
  tx(x = 0.085, y = 3300, label = paste(nrow(s14), "significant declines"), hjust = 0, size = 3.2, colour = col_dec) +
  scale_colour_manual(values = c(pooled = col_pool, other = "grey45")) + scale_linewidth_manual(values = c(pooled = 0.8, other = 0.4)) +
  scale_linetype_manual(values = setNames(c("solid", "42", "12"), sort(unique(need$loss)))) +
  scale_x_log10(breaks = c(0.1, 1, 10, 100), labels = c("0.1", "1", "10", "100")) +
  scale_y_log10(breaks = c(1, 10, 100, 1000), labels = c("1", "10", expression(10^2), expression(10^3))) +
  coord_cartesian(xlim = c(0.07, 100), ylim = c(0.4, 6000), expand = FALSE, clip = "off") +
  labs(x = "Time between samples (generations)", y = expression("Effective size, " * italic(N)[1]), tag = "b") + th +
  theme(panel.grid.major = element_line(colour = "grey93", linewidth = 0.25), plot.margin = margin(5, 58, 3, 5))
fig2 <- (p2a | p2b) + plot_layout(widths = c(1.5, 1))

## ---------------------------------------------------------------- write PNG (ragg) and PDF (quartz: system fonts, text stays editable) ----
save_fig <- function(p, stem, w, h) {
  ggsave(paste0(stem, ".png"), p, width = w, height = h, dpi = 400, device = ragg::agg_png, bg = "white")
  if (capabilities("aqua")) { grDevices::quartz(file = paste0(stem, ".pdf"), type = "pdf", width = w, height = h, family = FAM); print(p); invisible(grDevices::dev.off()) }
  else message("no quartz device: PDF not written (PNG only)") }
save_fig(fig1, paste0(OUT, "1_main"), W, H1)
save_fig(fig2, paste0(OUT, "2_main"), W, H2)
cat("font:", FAM, "| wrote", paste0(OUT, "1_main"), "and", paste0(OUT, "2_main"), "(.png, .pdf)\n")
