## fig-fig3-candidate-decline-sources.R  (2026-12-07)
## Fig. S40 of the supplement (Text S9), by decision of the PI on 2026-12-08. Drawn first as a candidate for a main-text Fig. 3, hence the file names.
## What the source papers report for the 50 species with the largest decline in the analysis table (tmp/dfpici_locise.csv), plus
## Lagenorhynchus acutus (significant decline): 51 species in 50 units (two Tomoplagia share a paper).
## The source papers were screened and the deciding facts were then checked against the sources a second time, independently of the first
## reading (Text S9; the notes of both readings are kept with the manuscript files and are not part of this repository). The classes drawn
## here are those after the check.
##   a  the 50 units by reading
##   b  each unit: largest decline in the table, whether a loss of that size fits drift at the population size the source reports, and what the source reports
## Input: figs/fig3_candidate_decline_sources_classes.tsv (one row per unit, compiled from the checked reports; `note` is a short line taken from the report).
## Output: figs/fig3_candidate_decline_sources.{png,pdf}.   Run from the repository root:  Rscript fig-fig3-candidate-decline-sources.R
if (!file.exists("functions-gendivmeta.R")) setwd(here::here())
Sys.setenv(FIGOUT = file.path(tempdir(), "fig"))                      # the main script writes its own figures to a temporary folder
source("fig-main-figures.R")                                          # data (d), theme, helpers

k <- read.delim("figs/fig3_candidate_decline_sources_classes.tsv", stringsAsFactors = FALSE, quote = "")
k$cls <- substr(k$reading, 1, 1)
hdr <- c(A = "Population declined or is very small, and the loss is of the order of drift at that size",
         B = "Population declining, small or isolated, but the loss exceeds drift at that size or the comparison is weak",
         C = "Not one population measured twice with one method",
         D = "Local turnover or a fluctuating series, no directional decline",
         E = "Translocation, captive founding or admixture",
         F = "Within sampling error, and the source reports no decline",
         G = "The authors report a loss, but the source gives no population size or trend")
colk <- c(A = col_dec, B = "#F29E38", C = "grey22", D = "grey38", E = "grey52", F = "grey64", G = "grey78")
stopifnot(all(k$cls %in% names(hdr)))
sigsp <- unique(d$Binomen.rotl[d$pvalue_color == -1])                 # species with a decline that passes the Bonferroni threshold in the analysis table
k$sig <- sapply(strsplit(k$species, "; "), function(s) any(s %in% sigsp))
k$name <- sapply(strsplit(k$species, "; "), function(s) if (length(s) == 1) s else paste0(s[1], ", ", paste(sub("^(.)[a-z]+ ", "\\1. ", s[-1]), collapse = ", ")))
k$read <- k$source_level %in% c("full_text", "partial")              # source paper read in full or in part; otherwise abstract only (one paper not opened)
k$drift <- c(compatible = "fits", too_large_for_reported_size = "exceeds", not_assessable = "no size")[k$drift_check]
n <- table(factor(k$cls, levels = names(hdr)))

## ---- rows of panel b: a header line per class, then its units from the largest decline down ----
k <- k[order(match(k$cls, names(hdr)), k$worst_pct), ]
row <- 0; k$row <- NA; hd <- data.frame(cls = names(hdr), row = NA, stringsAsFactors = FALSE)
for (g in names(hdr)) { row <- row + 1.45; hd$row[hd$cls == g] <- row; i <- which(k$cls == g); k$row[i] <- row + seq_along(i); row <- row + length(i) }
hd$lab <- paste0(hdr[hd$cls], " (", n[hd$cls], ")")
xn <- 1.72; x0 <- 3.0; xw <- 1.2 / -pc(-75); X <- function(p) x0 + pc(p) * xw   # names end at xn; change axis from -75% (x0 - 1.2) to 0 (x0)
xd <- 3.1; xt <- 3.82; ytop <- 0.1; ybot <- max(k$row) + 1.1; yleg <- ybot + 1.35; br <- c(-75, -50, -25, 0)
k$x <- X(k$worst_pct)
ts <- 2.4                                                             # text size of the rows
pb <- ggplot(k) +
  annotate("segment", x = X(br), xend = X(br), y = ytop + 0.6, yend = ybot - 0.4, colour = "grey90", linewidth = 0.25) +
  geom_segment(aes(x = x0, xend = x, y = row, yend = row, colour = cls), linewidth = 0.3, alpha = 0.6) +
  geom_point(data = k[k$read, ], aes(x, row, colour = cls), size = 1.5, shape = 16) +
  geom_point(data = k[!k$read, ], aes(x, row, colour = cls), size = 1.3, shape = 21, fill = "white", stroke = 0.45) +
  geom_text(aes(xn, row, label = name, fontface = ifelse(sig, "bold.italic", "italic")), family = FAM, size = ts, hjust = 1) +
  geom_text(aes(xd, row, label = drift), family = FAM, size = ts, hjust = 0, colour = "grey25") +
  geom_text(aes(xt, row, label = note), family = FAM, size = ts, hjust = 0, colour = "grey25") +
  geom_point(data = hd, aes(0.07, row, colour = cls), shape = 15, size = 1.9) +
  geom_text(data = hd, aes(0.16, row, label = lab, colour = cls), family = FAM, size = ts + 0.15, hjust = 0, fontface = "bold") +
  annotate("text", x = X(br), y = ybot, label = c(lab_pct(br[-4]), "0"), family = FAM, size = ts, vjust = 0.5) +
  annotate("text", x = c(xn, x0 - 0.6, xd, xt), y = ytop, label = c("Species", "Largest decline", "Loss vs drift", "What the source reports"), family = FAM, size = ts + 0.1, hjust = c(1, 0.5, 0, 0), fontface = "bold") +
  annotate("point", x = c(0.2, 1.75), y = yleg, shape = c(16, 21), size = c(1.5, 1.3), colour = "grey30", fill = "white", stroke = 0.45) +
  annotate("text", x = c(0.28, 1.83), y = yleg, label = c("source read in full or in part", "abstract only"), family = FAM, size = ts, hjust = 0, colour = "grey30") +
  annotate("text", x = 2.7, y = yleg, label = "bold: significant decline in the dataset.   Loss vs drift: at the population size the source reports", family = FAM, size = ts, hjust = 0, colour = "grey30") +
  scale_colour_manual(values = colk) + scale_y_reverse() +
  coord_cartesian(xlim = c(0, 7.1), ylim = c(yleg + 0.6, ytop - 0.6), expand = FALSE, clip = "off") +
  labs(tag = "b") + th + theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank(), plot.margin = margin(2, 2, 2, 2))

## ---- panel a: the 50 units by reading ----
b <- data.frame(cls = names(hdr), n = as.integer(n)); b$x1 <- cumsum(b$n); b$x0 <- b$x1 - b$n
short <- c(A = "population decline,\nloss fits drift", B = "declining or small,\nloss not drift", C = "not one\npopulation\ntwice", D = "turnover or\nfluctuation", E = "managed", F = "sampling\nerror", G = "")
pa <- ggplot(b) +
  geom_rect(aes(xmin = x0 + 0.08, xmax = x1 - 0.08, ymin = 0, ymax = 1, fill = cls)) +
  geom_text(aes((x0 + x1) / 2, 0.5, label = n), colour = "white", family = FAM, size = 3.1, fontface = "bold") +
  geom_text(aes((x0 + x1) / 2, -0.25, label = short[cls], colour = cls), family = FAM, size = ts, vjust = 1, lineheight = 0.9) +
  scale_fill_manual(values = colk) + scale_colour_manual(values = colk) +
  coord_cartesian(xlim = c(-4.2, 50.6), ylim = c(-1.95, 1.05), expand = FALSE, clip = "off") +
  labs(tag = "a") + th + theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank(), plot.margin = margin(4, 2, 0, 2))

fig3 <- pa / pb + plot_layout(heights = c(0.62, 7.7))
save_fig(fig3, "figs/fig3_candidate_decline_sources", W, 8.75)
cat("units by reading:", paste(names(n), as.integer(n), sep = " ", collapse = "; "), "| read in full or in part:", sum(k$read), "of", nrow(k),
    "| units with a significant decline:", sum(k$sig), "of which class A:", sum(k$sig & k$cls == "A"), "\n")
cat("wrote figs/fig3_candidate_decline_sources.{png,pdf}\n")
