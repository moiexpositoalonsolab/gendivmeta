## Distribution of per-row % change: new microsat SMM sim vs observed (matched rows)
##  A. overlaid densities (observed vs new sim vs old sim), clipped for visibility
##  B. robust dispersion (IQR) comparison + tail annotation

suppressWarnings({
  sim <- read.csv("tmp/micro_stable_all.csv", check.names=FALSE, stringsAsFactors=FALSE)
  dat <- read.csv(file.path("..","Supporting Data 3 (systematic review dataset)- Final Dataset.csv"),
                  check.names=FALSE, stringsAsFactors=FALSE)
})
num <- function(x) suppressWarnings(as.numeric(x))
dat$E <- num(dat[["Early.Diversity"]]); dat$R <- num(dat[["Recent.Diversity"]])
dat$obs_pct <- 100*(dat$R-dat$E)/dat$E

## match observed to the exact simulated rows (same RowID / design)
m <- merge(sim[,c("RowID","pct_change_sim")], dat[,c("RowID","obs_pct")], by="RowID")
m <- m[is.finite(m$pct_change_sim) & is.finite(m$obs_pct), ]
obs_pct <- m$obs_pct; sim_pct <- m$pct_change_sim

## old-sim per-row change (stable), for reference
old_pct <- NULL
if (file.exists("tmp/sim_vs_obs_perrow.csv")) {
  od <- read.csv("tmp/sim_vs_obs_perrow.csv", check.names=FALSE, stringsAsFactors=FALSE)
  od <- od[od$scenario=="stable_Ne_1000" & is.finite(od$pct_sim), ]; old_pct <- od$pct_sim
}

fam <- "serif"; col_obs <- "#C0392B"; col_new <- "#1F3A5F"; col_old <- "#8A8A8A"
IQR2 <- function(x) diff(quantile(x, c(.25,.75), na.rm=TRUE))
iqr_obs <- IQR2(obs_pct); iqr_new <- IQR2(sim_pct); iqr_old <- if(!is.null(old_pct)) IQR2(old_pct) else NA
tail_obs <- 100*mean(abs(obs_pct)>60, na.rm=TRUE); tail_new <- 100*mean(abs(sim_pct)>60, na.rm=TRUE)
dens <- function(x, lo, hi) density(x[x>=lo & x<=hi], na.rm=TRUE)

draw <- function() {
  par(mfrow=c(1,2), mar=c(4.3,4.4,3.0,1.2), mgp=c(2.5,0.6,0),
      tcl=-0.3, col.axis=col_old, fg="black", las=1)
  ## Panel A: density (clipped to +/-60 for visibility; tails noted in B)
  xlim <- c(-60,60)
  do <- dens(obs_pct, xlim[1], xlim[2]); dn <- dens(sim_pct, xlim[1], xlim[2])
  ymax <- max(do$y, dn$y)*1.05
  plot(NA, xlim=xlim, ylim=c(0,ymax), xlab="Per-row % change", ylab="Density", axes=FALSE)
  axis(1,col=col_old,col.ticks=col_old); axis(2,col=col_old,col.ticks=col_old); box(col=col_old)
  abline(v=0, col=col_old, lty=3)
  if(!is.null(old_pct)){ dol <- dens(old_pct, xlim[1], xlim[2])
    polygon(dol$x, dol$y, col=adjustcolor(col_old,0.25), border=col_old, lwd=1.1) }
  lines(do$x, do$y, col=col_obs, lwd=2.4); lines(dn$x, dn$y, col=col_new, lwd=2.4)
  mtext("A", side=3, adj=0, line=1.3, font=2, cex=1.2)
  mtext("per-row change (density clipped to +/-60%)", side=3, adj=0, line=0.2, cex=0.8, col=col_old)
  legend("topright", bty="n", lwd=2.4, cex=0.82, col=c(col_obs,col_new,col_old),
         legend=c("observed","new sim (A+B)","old sim"))
  ## Panel B: robust core spread (IQR)
  vals <- c(iqr_obs, iqr_new, iqr_old); cols <- c(col_obs,col_new,col_old)
  bp <- barplot(vals, col=cols, border=NA, ylim=c(0,max(vals,na.rm=TRUE)*1.18),
                ylab="IQR of per-row % change (robust)", axes=FALSE, names.arg=NA)
  axis(2, col=col_old, col.ticks=col_old)
  text(bp, vals, sprintf("%.1f", vals), pos=3, cex=0.9, xpd=NA)
  text(bp, -max(vals,na.rm=TRUE)*0.055, c("Observed","New sim","Old sim"),
       xpd=NA, cex=0.8, col=col_old)
  abline(h=iqr_obs, col=col_obs, lty=2, lwd=1.1)
  mtext("B", side=3, adj=0, line=1.3, font=2, cex=1.2)
  mtext(sprintf("core spread: ~10x too small -> ~%.1fx; obs tail |>60%%|=%.1f%% vs %.1f%%",
                iqr_obs/iqr_new, tail_obs, tail_new),
        side=3, adj=0, line=0.2, cex=0.78, col=col_old)
}

pdf("figs/micro_dist.pdf", width=9.2, height=4.4, family=fam, pointsize=11); draw(); dev.off()
png("figs/micro_dist.png", width=1840, height=880, res=200, family=fam); draw(); dev.off()

cat(sprintf("matched N=%d\n", nrow(m)))
cat(sprintf("IQR: observed=%.2f  new=%.2f  old=%.2f  (obs/new=%.1fx)\n",
            iqr_obs, iqr_new, iqr_old, iqr_obs/iqr_new))
cat(sprintf("SD:  observed=%.2f  new=%.2f\n", sd(obs_pct), sd(sim_pct)))
cat(sprintf("tail |>60%%|: observed=%.1f%%  new=%.1f%%\n", tail_obs, tail_new))
cat("wrote figs/micro_dist.pdf / .png\n")
