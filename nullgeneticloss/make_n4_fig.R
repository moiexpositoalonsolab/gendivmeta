## N4 visualization: per-row change is noise, not a shared signal
## Two panels:
##  A. Simulated vs observed per-row % change (one scenario) -> flat cloud, r~0
##  B. Spread of observed vs matched-simulated change across all scenarios (~10x)

suppressWarnings({
  d  <- read.csv("tmp/sim_vs_obs_perrow.csv", check.names=FALSE, stringsAsFactors=FALSE)
  cr <- read.csv("tmp/sim_vs_obs_correlation.csv", check.names=FALSE, stringsAsFactors=FALSE)
})

## drop non-finite simulated values
d <- d[is.finite(d$pct_sim) & is.finite(d$obs_pct), ]

fam <- "serif"  # Times-like in standalone Rscript
col_red  <- "#C0392B"
col_grey <- "#8A8A8A"
col_navy <- "#1F3A5F"

ord  <- c("stable_Ne_100","stable_Ne_1000","stable_Ne_10000",
          "decline_1pct_recent","decline_5pct_recent","decline_10pct_recent",
          "decline_20pct_recent","decline_50pct_recent","decline_75pct_recent")
labs <- c("Stable Ne=100","Stable Ne=1000","Stable Ne=10000",
          "Decline 1%","Decline 5%","Decline 10%",
          "Decline 20%","Decline 50%","Decline 75%")

pdf("figs/n4_noise.pdf", width=9.2, height=4.3, family=fam, pointsize=11)
par(mfrow=c(1,2), mar=c(5.4,4.4,2.6,1.2), mgp=c(2.5,0.6,0),
    tcl=-0.3, col.axis=col_grey, fg="black", las=1)

## ---- Panel A: scatter for the 50% decline scenario ----
sc <- "decline_50pct_recent"
a  <- d[d$scenario==sc, ]
r  <- cr$r_pearson[cr$scenario==sc]

## clip extreme observed outliers just for the view (note in caption)
xlim <- c(-15, 15); ylim <- c(-60, 60)
plot(a$pct_sim, a$obs_pct, xlim=xlim, ylim=ylim,
     xlab="Simulated per-row change (%)", ylab="Observed per-row change (%)",
     pch=21, bg=adjustcolor(col_grey,0.35), col=adjustcolor(col_grey,0.6),
     cex=0.8, axes=FALSE)
axis(1, col=col_grey, col.ticks=col_grey); axis(2, col=col_grey, col.ticks=col_grey)
box(col=col_grey)
abline(h=0, col=col_grey, lty=3); abline(v=0, col=col_grey, lty=3)
## flat regression fit
fit <- lm(obs_pct ~ pct_sim, data=a)
xs  <- seq(xlim[1], xlim[2], length.out=50)
lines(xs, predict(fit, newdata=data.frame(pct_sim=xs)), col=col_red, lwd=2.2)
mtext("A", side=3, adj=0, line=1.0, font=2, cex=1.2)
mtext("50% decline scenario", side=3, adj=0, line=0.0, cex=0.85, col=col_grey)
legend("topright", bty="n", text.col="black",
       legend=bquote(r == .(sprintf("%+.3f", r))))

## ---- Panel B: spread comparison across scenarios ----
cr2 <- cr[match(ord, cr$scenario), ]
sd_obs <- cr2$sd_obs[1]  # constant (same observed data)

plot(NA, xlim=c(0.5, length(ord)+0.5), ylim=c(0, max(sd_obs)*1.08),
     xlab="", ylab="SD of per-row change (%)", axes=FALSE)
axis(1, at=seq_along(ord), labels=FALSE, col=col_grey, col.ticks=col_grey)
text(seq_along(ord), par("usr")[3]-diff(par("usr")[3:4])*0.02, labels=labs,
     srt=35, adj=1, xpd=NA, cex=0.72, col=col_grey)
axis(2, col=col_grey, col.ticks=col_grey); box(col=col_grey)
## observed spread line
abline(h=sd_obs, col=col_red, lwd=2, lty=2)
text(length(ord)+0.35, sd_obs, sprintf("observed  %.1f", sd_obs),
     col=col_red, pos=3, offset=0.3, cex=0.8, xpd=NA)
## simulated spread as navy lollipops
for(i in seq_along(ord)){
  segments(i, 0, i, cr2$sd_sim[i], col=col_navy, lwd=2)
  points(i, cr2$sd_sim[i], pch=19, col=col_navy, cex=1.1)
}
mtext("B", side=3, adj=0, line=1.0, font=2, cex=1.2)
mtext(sprintf("observed spread %.0f–%.0f%s wider than any simulation",
              sd_obs/max(cr2$sd_sim), sd_obs/min(cr2$sd_sim), "×"),
      side=3, adj=0, line=0.0, cex=0.85, col=col_grey)

dev.off()

## also a PNG for quick viewing
png("figs/n4_noise.png", width=1840, height=860, res=200, family=fam)
par(mfrow=c(1,2), mar=c(5.4,4.4,2.6,1.2), mgp=c(2.5,0.6,0),
    tcl=-0.3, col.axis=col_grey, fg="black", las=1)
plot(a$pct_sim, a$obs_pct, xlim=xlim, ylim=ylim,
     xlab="Simulated per-row change (%)", ylab="Observed per-row change (%)",
     pch=21, bg=adjustcolor(col_grey,0.35), col=adjustcolor(col_grey,0.6),
     cex=0.8, axes=FALSE)
axis(1, col=col_grey, col.ticks=col_grey); axis(2, col=col_grey, col.ticks=col_grey)
box(col=col_grey)
abline(h=0, col=col_grey, lty=3); abline(v=0, col=col_grey, lty=3)
lines(xs, predict(fit, newdata=data.frame(pct_sim=xs)), col=col_red, lwd=2.2)
mtext("A", side=3, adj=0, line=1.0, font=2, cex=1.2)
mtext("50% decline scenario", side=3, adj=0, line=0.0, cex=0.85, col=col_grey)
legend("topright", bty="n", text.col="black",
       legend=bquote(r == .(sprintf("%+.3f", r))))
plot(NA, xlim=c(0.5, length(ord)+0.5), ylim=c(0, max(sd_obs)*1.08),
     xlab="", ylab="SD of per-row change (%)", axes=FALSE)
axis(1, at=seq_along(ord), labels=FALSE, col=col_grey, col.ticks=col_grey)
text(seq_along(ord), par("usr")[3]-diff(par("usr")[3:4])*0.02, labels=labs,
     srt=35, adj=1, xpd=NA, cex=0.72, col=col_grey)
axis(2, col=col_grey, col.ticks=col_grey); box(col=col_grey)
abline(h=sd_obs, col=col_red, lwd=2, lty=2)
text(length(ord)+0.35, sd_obs, sprintf("observed  %.1f", sd_obs),
     col=col_red, pos=3, offset=0.3, cex=0.8, xpd=NA)
for(i in seq_along(ord)){
  segments(i, 0, i, cr2$sd_sim[i], col=col_navy, lwd=2)
  points(i, cr2$sd_sim[i], pch=19, col=col_navy, cex=1.1)
}
mtext("B", side=3, adj=0, line=1.0, font=2, cex=1.2)
mtext(sprintf("observed spread %.0f–%.0f%s wider than any simulation",
              sd_obs/max(cr2$sd_sim), sd_obs/min(cr2$sd_sim), "×"),
      side=3, adj=0, line=0.0, cex=0.85, col=col_grey)
dev.off()

cat("wrote figs/n4_noise.pdf and figs/n4_noise.png\n")
cat("Panel A r =", round(cr$r_pearson[cr$scenario==sc],3), "\n")
cat("sd_obs =", round(sd_obs,1), " max sd_sim =", round(max(cr2$sd_sim),2),
    " ratio =", round(sd_obs/max(cr2$sd_sim),1), "\n")
