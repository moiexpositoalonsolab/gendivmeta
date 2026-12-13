## fig-fig2-candidate-triage.R  (2026-11-27; main-text Fig. 2 since 2026-12-12)
## Main-text Fig. 2 (panels a-c). Drawn first as a candidate next to the two-panel figs/fig2_main.* of fig-main-figures.R, hence the file names.
## Three panels on population genetic modelling:
##   a  effective size implied by each decline (as in fig-main-figures.R), one label per species, the significant declines sorted by what
##      the source papers say about the population (classes and their basis in figs/fig2_candidate_triage_classes.tsv; the papers, with
##      what each reports, are in figs/table_s30_significant_declines.tsv, Table S30 of the supplement)
##   b  effective size needed for a given loss (panel b of fig-main-figures.R, without the line at the median sample size)
##   c  what the meta-analysis would report if every population had declined by a known amount: pooled log-ratio estimate of the hierarchical
##      model on data simulated under each study's own design (nullgeneticloss/tmp/lnrr_isoline_clean.csv, R/27), by ancestral effective size
## Output: figs/fig2_candidate_triage.{png,pdf}.   Run from the repository root:  Rscript fig-fig2-candidate-triage.R
if (!file.exists("functions-gendivmeta.R")) setwd(here::here())
Sys.setenv(FIGOUT = file.path(tempdir(), "fig"))                      # the main script writes its own figures to a temporary folder
source("fig-main-figures.R")                                          # data, theme, helpers, and the current panels (p2a, p2b)

## ---- classes of the 14 significant declines ----
## A class applies to every significant observation of the species, unless the file names one observation by its percentage change (column pct)
## and gives it its own label: the two bear observations are two populations with different readings (full-text read of 2026-12-07, Text S9).
cls <- read.delim("figs/fig2_candidate_triage_classes.tsv", stringsAsFactors = FALSE)
stopifnot(all(s14$Binomen.rotl %in% cls$species))
kcls <- sapply(seq_len(nrow(s14)), function(i) { j <- which(cls$species == s14$Binomen.rotl[i] & (is.na(cls$pct) | abs(cls$pct - s14$Percent.Change[i]) < 0.05)); stopifnot(length(j) == 1); j })
s14$cls <- cls$class[kcls]; s14$name <- ifelse(is.na(cls$label[kcls]) | cls$label[kcls] == "", s14$Binomen.rotl, cls$label[kcls])
## A reported decline that the text names and that does not pass the threshold on Shaw's g (class "decline_ns" in the class file: the kakapo,
## z = -3.6 on g, -4.3 on its reported error) is listed with the reported declines and drawn as a red ring in panels a and b (panel b: PI, 2026-12-12). It is not one of the 14.
cx <- cls[cls$class == "decline_ns", ]
ex <- do.call(rbind, lapply(seq_len(nrow(cx)), function(i) { z <- dd[dd$Binomen.rotl == cx$species[i] & abs(dd$Percent.Change - cx$pct[i]) < 0.05, ]; stopifnot(nrow(z) == 1, z$trend == "ns"); z }))
s14$sig <- TRUE; sa <- s14
if (!is.null(ex)) { ex$cls <- "decline"; ex$name <- ex$Binomen.rotl; ex$sig <- FALSE; sa <- dplyr::bind_rows(s14, ex) }
hdr <- c(decline = "reported population declines", other = "turnover, cohorts or no decline")
lab <- sa %>% group_by(name, Binomen.rotl, cls) %>% summarise(ym = mean(y), .groups = "drop") %>% arrange(cls, desc(ym))
rows <- do.call(rbind, lapply(names(hdr), function(k) rbind(data.frame(name = NA, cls = k, head = TRUE), data.frame(name = lab$name[lab$cls == k], cls = k, head = FALSE))))
rows$ylab <- seq(pc(-21), pc(-76), length.out = nrow(rows))
lab$ylab <- rows$ylab[match(lab$name, rows$name)]; sa$ylab2 <- lab$ylab[match(sa$name, lab$name)]
colc <- c(decline = col_dec, other = "grey40")

## ---- panel a ----
qa <- ggplot(dd, aes(xN, y)) +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
  geom_line(data = iso, aes(group = t), colour = "grey60", linewidth = 0.35) +
  geom_text(data = isol, aes(label = lab, hjust = hj), colour = "grey35", size = 2.5, family = FAM, fontface = "italic") +
  geom_point(data = function(z) z[z$trend == "ns", ], aes(size = gen), colour = col_ns, alpha = 0.45, shape = 16) +
  geom_segment(data = sa, aes(x = name_x + 0.06, xend = xN, y = ylab2, yend = y, colour = cls), alpha = 0.5, linewidth = 0.25) +
  geom_point(data = sa[sa$cls == "decline" & sa$sig, ], aes(size = gen), colour = col_dec, alpha = 0.9, shape = 16) +
  geom_point(data = sa[sa$cls == "decline" & !sa$sig, ], aes(size = gen), colour = col_dec, fill = "white", shape = 21, stroke = 0.6) +
  geom_point(data = sa[sa$cls == "other", ], aes(size = gen), colour = "grey40", fill = "white", shape = 21, stroke = 0.45) +
  geom_text(data = lab, aes(x = name_x, y = ylab, label = name, colour = cls), family = FAM, fontface = "italic", size = 2.85, hjust = 1) +
  geom_text(data = rows[rows$head, ], aes(x = name_x, y = ylab, label = hdr[cls], colour = cls), family = FAM, size = 2.7, hjust = 1) +
  scale_colour_manual(values = colc) +
  scale_size_continuous(range = c(0.5, 4.2), limits = c(0.1, 100)) +
  scale_x_continuous(breaks = -6:0, labels = c(expression(10^6), expression(10^5), expression(10^4), expression(10^3), expression(10^2), "10", "1")) +
  scale_y_continuous(breaks = pc(br2), labels = lab_pct(br2)) + coord_cartesian(xlim = x2, ylim = y2, expand = FALSE) +
  labs(x = expression("Effective size implied by drift, " * italic(N)[1]), y = ylab_change, tag = "a") + th +
  theme(panel.grid.major = element_line(colour = "grey93", linewidth = 0.25))
for (i in seq_len(nrow(lab))) { f <- file.path("figs/silhouettes", paste0(gsub(" ", "_", lab$Binomen.rotl[i]), ".png"))
  if (file.exists(f)) qa <- qa + annotation_custom(sil(f, if (lab$cls[i] == "decline") 0.3 else 0.55), xmin = -6.25, xmax = -5.6, ymin = lab$ylab[i] - 0.045, ymax = lab$ylab[i] + 0.045) }
qa <- qa + geom_point(data = gl2, aes(size = gen), colour = "grey45", shape = 16) +
  geom_text(data = gl2, aes(x = xN + 0.3, label = c("1 generation", "50", "100")), size = 2.6, colour = "grey35", family = FAM, hjust = 0)

## ---- panel b: as in fig-main-figures.R, with the 14 declines marked as in panel a ----
ib <- which(sapply(p2b$layers, function(l) inherits(l$geom, "GeomPoint"))); stopifnot(length(ib) == 1)
qb <- p2b; qb$layers[[ib]] <- NULL
im <- which(sapply(qb$layers, function(l) inherits(l$geom, "GeomHline") || any(grepl("median sample", as.character(c(l$aes_params$label, l$data$label))))))
stopifnot(length(im) == 2); qb$layers[im] <- NULL                    # no line at the median number of individuals genotyped (PI, 2026-12-06: effective size is generally far below census size, so the comparison adds nothing)
qb <- qb + geom_point(data = s14[s14$cls == "decline", ], aes(tg, N1), colour = col_dec, alpha = 0.9, size = 2, shape = 16, inherit.aes = FALSE) +
  geom_point(data = s14[s14$cls == "other", ], aes(tg, N1), colour = "grey40", fill = "white", size = 1.8, shape = 21, stroke = 0.45, inherit.aes = FALSE)
if (!is.null(ex)) qb <- qb + geom_point(data = ex, aes(tg, N1), colour = col_dec, fill = "white", size = 1.8, shape = 21, stroke = 0.6, inherit.aes = FALSE)   # the kakapo: red ring, as in panel a

## ---- panel c: pooled change recovered from a known decline of every population ----
sim <- read.csv("nullgeneticloss/tmp/lnrr_isoline_clean.csv", stringsAsFactors = FALSE)
simsum <- read.csv("nullgeneticloss/tmp/lnrr_isoline_clean_summary.csv", stringsAsFactors = FALSE)
fx <- function(p) -log10(1 - p / 100)                                 # decline on the scale of the fraction that remains (log)
sim$x <- fx(sim$decline_pct); sim$yy <- pc(sim$pct_intercept_mean); sim$Ne <- factor(sim$Ne_anc)
nc <- nul[nul$set == "all", ]; yc <- pc(c(-8.6, 1.5)); xc <- c(-0.06, 2.12)
cross <- data.frame(Ne = factor(simsum$Ne_anc), x = fx(simsum$decline_at_primary), yy = pooled$raw_center)
nel <- data.frame(Ne = factor(c(100, 500, 2000, 10000)), lab = c("Ne = 100", "500", "2,000", "10,000"))
## the curves join the simulated points with straight segments on the plotted axis. Where the next simulated point is below the panel, the segment is cut at the panel edge.
clipb <- do.call(rbind, lapply(split(sim, sim$Ne), function(z) { z <- z[order(z$x), ]; k <- which(z$yy < yc[1])[1]
  if (is.na(k)) NULL else { w <- (yc[1] - z$yy[k - 1]) / (z$yy[k] - z$yy[k - 1]); data.frame(Ne = z$Ne[1], x = z$x[k - 1] + w * (z$x[k] - z$x[k - 1]), yy = yc[1]) } }))
simc <- rbind(sim[sim$yy > yc[1], c("Ne", "x", "yy")], clipb); simc <- simc[order(simc$Ne, simc$x), ]
ends <- do.call(rbind, lapply(split(simc, simc$Ne), function(z) data.frame(Ne = z$Ne[1], x = z$x[nrow(z)], yy = z$yy[nrow(z)], out = z$Ne[1] %in% clipb$Ne))); ends$lab <- nel$lab[match(ends$Ne, nel$Ne)]
greys <- c(`100` = "grey10", `500` = "grey30", `2000` = "grey45", `10000` = "grey60")
qc <- ggplot(sim, aes(x, yy, group = Ne, colour = Ne)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = pc(nc$null_q025), ymax = pc(nc$null_q975), fill = "grey90") +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
  geom_hline(yintercept = pooled$raw_center, colour = col_pool, linewidth = 0.6) +
  geom_line(data = simc, linewidth = 0.5) + geom_point(data = sim[sim$yy > yc[1], ], size = 0.9, shape = 16) +
  geom_point(data = cross[cross$Ne != "10000", ], colour = col_pool, size = 1.9, shape = 16) +
  geom_point(data = cross[cross$Ne == "10000", ], colour = col_pool, fill = "white", size = 1.7, shape = 21, stroke = 0.6) +          # at Ne = 10,000 the crossing is a lower bound
  geom_text(data = ends[ends$out, ], aes(x = x + ifelse(Ne == "2000", 0.05, -0.06), label = lab, hjust = ifelse(Ne == "2000", 0, 1)), vjust = 0, nudge_y = 0.004, size = 2.6, family = FAM, fontface = "italic", colour = "grey30") +
  geom_text(data = ends[!ends$out, ], aes(label = lab), hjust = 1, vjust = 1, nudge_x = 0, nudge_y = -0.006, size = 2.6, family = FAM, fontface = "italic", colour = "grey30") +
  tx(x = xc[2] + 0.04, y = pooled$raw_center, label = paste0(lab_pct(pooled$center_pct, 1), " (pooled)"), hjust = 0, size = 3, colour = col_pool) +
  tx(x = xc[1] + 0.05, y = pc(nc$null_q975) + 0.002, label = "grey: range with no change", hjust = 0, vjust = 0, size = 2.5, colour = "grey40", fontface = "italic") +
  scale_colour_manual(values = greys) +
  scale_x_continuous(breaks = fx(c(0, 25, 50, 75, 90, 99)), labels = c("0", "", "50", "75", "90", "99%")) +
  scale_y_continuous(breaks = pc(c(0, -2, -4, -6, -8)), labels = lab_pct(c(0, -2, -4, -6, -8))) +
  coord_cartesian(xlim = xc, ylim = yc, expand = FALSE, clip = "off") +
  labs(x = "Decline of every population (simulated)", y = "Pooled change recovered", tag = "c") + th +
  theme(panel.grid.major = element_line(colour = "grey93", linewidth = 0.25), plot.margin = margin(5, 58, 3, 5))

fig2c <- (qa | (qb / qc)) + plot_layout(widths = c(1.5, 1))
save_fig(fig2c, "figs/fig2_candidate_triage", W, 5.0)
cat("crossings of the pooled estimate (decline of every population, %):", paste(simsum$Ne_anc, round(simsum$decline_at_primary), sep = ": ", collapse = "; "), "\n")
cat("wrote figs/fig2_candidate_triage.{png,pdf}\n")
