# fig-e3-fig2b-candidate.R  (side task E3, 2026-10-25)
# Candidate replacement for main-text Fig. 2b (PI decision D2): effective size N1 that produces a heterozygosity change of
# -1.5%, -5% and -10% through drift alone after t generations, N1 = 1 / (2 (1 - (1 - X)^(1/t))) (He_t / He_0 = (1 - 1/(2 N1))^t),
# t = 0.5-100, log-log axes; overlaid: the 14 Bonferroni-significant declines on Shaw's g (pvalue_color == -1), t = Gen.interval,
# N1 = N1_new_t from tmp/inversion_fixed.csv (E1, corrected inversion); horizontal reference: median number of individuals
# genotyped in the first sample (Early.Sample.N) of those 14 observations (tmp/dfpici_locise.csv, same row order).
# Output: figs/fig2b_candidate_N1_needed.pdf (cairo, fonts embedded) and .png (600 dpi), 90 x 90 mm; tmp/e3_fig2b_points.csv.
setwd("/Users/moisesexpositoalonso/Google Drive/masterprojects/extinction/Response-GenDivMetaAnalysis/gendivmeta")
inv <- read.csv("tmp/inversion_fixed.csv"); d <- read.csv("tmp/dfpici_locise.csv")
stopifnot(nrow(inv) == nrow(d), all(inv$Binomen.rotl == d$Binomen.rotl), max(abs(inv$Percent.Change - d$Percent.Change)) < 1e-8)
s <- which(inv$pvalue_color == -1); stopifnot(length(s) == 14)
pts <- data.frame(observation = d$observation[s], species = inv$Binomen.rotl[s], Percent.Change = inv$Percent.Change[s],
                  t = inv$Gen.interval[s], N1 = inv$N1_new_t[s], n_first = d$Early.Sample.N[s], n_second = d$Recent.Sample.N[s])
pts$N1_below_n_first <- pts$N1 < pts$n_first
write.csv(pts, "tmp/e3_fig2b_points.csv", row.names = FALSE)
n_ref <- median(pts$n_first)
N1_needed <- function(X, t) 1 / (2 * (1 - (1 - X)^(1 / t)))
tt <- exp(seq(log(0.5), log(100), length.out = 400))
X <- c(0.015, 0.05, 0.10); labs <- expression(-1.5*"%", -5*"%", -10*"%")  # plotmath gives a true minus sign
col_curve <- c("#0f3f7f", "#2a6cc4", "#5b9ae6"); lty_curve <- c(1, 2, 4); lwd_curve <- c(2, 1.6, 1.6)
col_pt <- "#e34948"; col_ref <- "#8a8984"; col_txt <- "#0b0b0b"; col_txt2 <- "#52514e"
xmin <- 0.5
draw <- function() {
  par(mar = c(3.1, 3.5, 0.6, 2.6), mgp = c(1.8, 0.35, 0), tcl = -0.25, las = 1, cex.axis = 0.72, cex.lab = 0.8,
      family = "Helvetica", col.axis = col_txt2, fg = col_txt2, bg = "white")
  plot(NA, xlim = c(xmin, 100), ylim = c(0.4, 5000), log = "xy", axes = FALSE, xaxs = "i",
       xlab = "Generations between samples, t", ylab = "")
  title(ylab = expression("Effective size " * italic(N)[1] * " (individuals)"), line = 2.3, cex.lab = 0.8)
  xt <- c(0.5, 1, 2, 5, 10, 20, 50, 100); yt <- c(1, 10, 100, 1000)
  abline(h = yt, v = xt, col = "#ecebe7", lwd = 0.6)
  axis(1, at = xt, labels = c("0.5", "1", "2", "5", "10", "20", "50", "100"), lwd = 0.6)
  axis(2, at = yt, labels = c("1", "10", "100", "1,000"), lwd = 0.6)
  axis(2, at = c(2:9, seq(20, 90, 10), seq(200, 900, 100), 2000:5 * 1000)[c(2:9, seq(20, 90, 10), seq(200, 900, 100), 2000:5 * 1000) <= 5000], labels = FALSE, tcl = -0.12, lwd = 0.5)
  box(lwd = 0.6)
  abline(h = n_ref, col = col_ref, lty = 2, lwd = 1)
  text(95, n_ref, sprintf("median genotyped (%s)", format(n_ref)), adj = c(1, 1.6), cex = 0.58, col = col_txt2)
  for (i in seq_along(X)) {
    lines(tt, N1_needed(X[i], tt), col = col_curve[i], lty = lty_curve[i], lwd = lwd_curve[i])
    text(100 * 1.06, N1_needed(X[i], 100), labs[i], adj = c(0, 0.5), xpd = NA, cex = 0.66, col = col_txt)
  }
  text(100 * 1.06, N1_needed(0.015, 100) * 2.1, expression(Delta*"He"), adj = c(0, 0.5), xpd = NA, cex = 0.62, col = col_txt2)
  inr <- pts$t >= xmin
  points(pts$t[inr], pts$N1[inr], pch = 21, bg = col_pt, col = "white", lwd = 0.7, cex = 0.95)
  # the one decline with t < 0.5 generations (Lagenorhynchus acutus, t = 0.08) is drawn on the left edge
  if (any(!inr)) {
    points(rep(xmin, sum(!inr)), pts$N1[!inr], pch = 21, bg = col_pt, col = "white", lwd = 0.7, cex = 0.95, xpd = NA)
    text(xmin * 1.12, pts$N1[!inr], sprintf("t = %.2f", pts$t[!inr]), adj = c(0, 0.5), cex = 0.52, col = col_txt2)
  }
  legend("topleft", legend = "Significant declines (n = 14)", pch = 21, pt.bg = col_pt, col = "white", pt.lwd = 0.7, pt.cex = 0.95,
         bty = "n", cex = 0.62, text.col = col_txt, inset = c(0.01, 0.005))
}
w <- 90 / 25.4
# cairo is not loadable on this machine (missing X11 libSM), so: base pdf() + Ghostscript font embedding; PNG rendered from the PDF by gs.
Sys.setenv(R_GSCMD = "/usr/local/bin/gs")
f_raw <- "tmp/e3_fig2b_raw.pdf"; f_pdf <- "figs/fig2b_candidate_N1_needed.pdf"; f_png <- "figs/fig2b_candidate_N1_needed.png"
pdf(f_raw, width = w, height = w, family = "Helvetica", useDingbats = FALSE); draw(); invisible(dev.off())
embedFonts(f_raw, outfile = f_pdf, options = "-dPDFSETTINGS=/prepress -dEmbedAllFonts=true -dSubsetFonts=true")
system2("/usr/local/bin/gs", c("-q", "-dSAFER", "-dBATCH", "-dNOPAUSE", "-sDEVICE=png16m", "-r600", "-dTextAlphaBits=4", "-dGraphicsAlphaBits=4",
                               paste0("-sOutputFile=", shQuote(f_png)), shQuote(f_pdf)))
unlink(f_raw)
cat(sprintf("14 declines: median N1 %.1f (range %.2f-%.1f); median first-sample n %.1f; N1 < first-sample n: %d of 14\n",
            median(pts$N1), min(pts$N1), max(pts$N1), n_ref, sum(pts$N1_below_n_first)))
cat("N1 needed for -1.5% at t = 2, 5, 10:", round(N1_needed(0.015, c(2, 5, 10)), 1), "\n")
cat("N1 needed for -5% at t = 2, 5, 10:", round(N1_needed(0.05, c(2, 5, 10)), 1), "\n")
cat("N1 needed for -10% at t = 2, 5, 10:", round(N1_needed(0.10, c(2, 5, 10)), 1), "\n")
cat("points below the -10% curve:", sum(pts$N1 < N1_needed(0.10, pts$t)), "; between -5% and -10%:", sum(pts$N1 >= N1_needed(0.10, pts$t) & pts$N1 < N1_needed(0.05, pts$t)), "\n")
