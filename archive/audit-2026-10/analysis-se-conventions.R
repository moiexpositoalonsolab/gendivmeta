## analysis-se-conventions.R  (audit B2, 2026-10-25)
## Question: compute_diversity_change() converts a reported SD to an SE by dividing by sqrt(individuals).
## Shaw's ES.*.SD equals the reported SD (SD rows) or SE x sqrt(N.Loci) (SE rows): the reported errors are
## ACROSS LOCI, so the SE of a study's mean is SD/sqrt(L). How much do the % change results depend on this?
suppressPackageStartupMessages({library(dplyr); library(MCMCglmm)})
set.seed(20261024)
d  <- read.csv("Supporting Data 3 (systematic review dataset)- Final Dataset.csv", check.names=TRUE, stringsAsFactors=FALSE)
num <- function(x) suppressWarnings(as.numeric(x))
for (c in c("Early.Error","Recent.Error","Early.Sample.N","Recent.Sample.N","N.Loci","ES.Early.SD","ES.Recent.SD","ES.Early.N","ES.Recent.N","Early.Diversity","Recent.Diversity","HedgesG","HedgesG.err")) d[[c]] <- num(d[[c]])

build <- function(sub, label){
  r <- d[sub$observation, ]
  stopifnot(all(abs(r$Early.Diversity - sub$Early.Diversity) < 1e-6, na.rm=TRUE))
  se_cur <- function(err, n, type) ifelse(type=="SD", err/sqrt(n), ifelse(type=="SE", err, ifelse(type=="95CL", (err/2)/1.96, NA)))
  se_loc <- function(err, L, type) ifelse(type=="SD", err/sqrt(L), ifelse(type=="SE", err, ifelse(type=="95CL", (err/2)/1.96, NA)))
  r$SEe_cur <- se_cur(r$Early.Error, r$Early.Sample.N, r$Error.Type); r$SEr_cur <- se_cur(r$Recent.Error, r$Recent.Sample.N, r$Error.Type)
  r$SEe_loc <- se_loc(r$Early.Error, r$N.Loci, r$Error.Type);        r$SEr_loc <- se_loc(r$Recent.Error, r$N.Loci, r$Error.Type)
  r$SEe_es  <- r$ES.Early.SD/sqrt(r$ES.Early.N);                       r$SEr_es  <- r$ES.Recent.SD/sqrt(r$ES.Recent.N)
  pct <- 100*(r$Recent.Diversity - r$Early.Diversity)/r$Early.Diversity
  out <- data.frame(PaperID=r$PaperID, Binomen=r$Binomen.rotl, Error.Type=r$Error.Type, pct=pct,
                    se_cur = 100*sqrt(r$SEe_cur^2 + r$SEr_cur^2)/r$Early.Diversity,
                    se_loc = 100*sqrt(r$SEe_loc^2 + r$SEr_loc^2)/r$Early.Diversity,
                    se_es  = 100*sqrt(r$SEe_es^2  + r$SEr_es^2 )/r$Early.Diversity,
                    se_delta_loc = sqrt((100/r$Early.Diversity)^2*r$SEr_loc^2 + (100*r$Recent.Diversity/r$Early.Diversity^2)^2*r$SEe_loc^2),
                    se_rmd = sub$SE.Percent.Change, HedgesG=r$HedgesG, HedgesG.err=r$HedgesG.err, n=r$Early.Sample.N, L=r$N.Loci)
  out$subset <- label; out
}
p <- build(read.csv("tmp/dfpici.csv", check.names=TRUE), "clean pi/He")
m <- build(read.csv("tmp/dfmci.csv",  check.names=TRUE), "clean AR/A")
cat("check: current-convention SE reproduces the Rmd SE.Percent.Change? median |diff| pi/He =", median(abs(p$se_cur - p$se_rmd), na.rm=TRUE), "\n")
cat("loci-based (Error/sqrt(L)) vs ES-based (ES.SD/sqrt(ES.N)): median ratio pi/He =", median(p$se_loc/p$se_es, na.rm=TRUE), "\n")
summ <- function(x, lab) cat(sprintf("%-12s median SE: current %.2f | loci %.2f | ES %.2f | delta(loci) %.2f ; ratio loci/current median %.2f; rows SE<5: cur %d loci %d (n=%d)\n", lab,
  median(x$se_cur,na.rm=T), median(x$se_loc,na.rm=T), median(x$se_es,na.rm=T), median(x$se_delta_loc,na.rm=T), median(x$se_loc/x$se_cur,na.rm=T), sum(x$se_cur<5,na.rm=T), sum(x$se_loc<5,na.rm=T), nrow(x)))
summ(p,"pi/He"); summ(m,"AR/A")
for (et in c("SD","SE")) cat(sprintf("  pi/He %s rows: median loci/current SE ratio = %.2f\n", et, median((p$se_loc/p$se_cur)[p$Error.Type==et], na.rm=TRUE)))

wmean <- function(y, se){ ok <- is.finite(y)&is.finite(se)&se>0; w <- 1/se[ok]^2; mu <- sum(w*y[ok])/sum(w); c(mean=mu, ci=1.96*sqrt(1/sum(w)), n=sum(ok)) }
fit <- function(x, secol){
  df <- x[is.finite(x$pct) & is.finite(x[[secol]]) & x[[secol]]>0 & abs(x$pct) < 200, ]
  df$y <- df$pct; df$var <- df[[secol]]^2
  prior <- list(R=list(V=1,nu=0.002), G=list(G1=list(V=1,nu=0.002)))
  mod <- MCMCglmm(y ~ 1, random=~PaperID, data=df, mev=df$var, prior=prior, nitt=33000, burnin=3000, thin=10, verbose=FALSE)
  s <- summary(mod)$solutions
  c(n=nrow(df), int=s[1,1], lo=s[1,2], hi=s[1,3], pMCMC=s[1,5])
}
res <- list()
for (nm in c("clean pi/He","clean AR/A")) { x <- if (nm=="clean pi/He") p else m
  for (sc in c("se_cur","se_loc","se_delta_loc")) {
    f <- fit(x, sc); wm <- wmean(x$pct, x[[sc]])
    res[[length(res)+1]] <- data.frame(subset=nm, se_convention=sc, n=f["n"], mcmc_intercept=f["int"], hpi_lo=f["lo"], hpi_hi=f["hi"], pMCMC=f["pMCMC"], wmean=wm["mean"], wmean_ci=wm["ci"])
    cat(sprintf("%s | %s | MCMC %% intercept %.2f [%.2f, %.2f] pMCMC %.3f | weighted mean %.2f +/- %.2f\n", nm, sc, f["int"], f["lo"], f["hi"], f["pMCMC"], wm["mean"], wm["ci"]))
  } }
res <- do.call(rbind, res); write.csv(res, "tmp/se_conventions.csv", row.names=FALSE)

## kakapo
k <- p[grepl("Strigops", p$Binomen), ]; print(k[, c("PaperID","pct","se_cur","se_loc","HedgesG","HedgesG.err","n","L")])
cat("kakapo z (SE = sqrt(err)):", k$HedgesG/sqrt(k$HedgesG.err), " two-sided p:", 2*pnorm(-abs(k$HedgesG/sqrt(k$HedgesG.err))), " Bonferroni threshold 0.05/916 =", 0.05/916, "\n")
q <- read.csv("nullgeneticloss/tmp/smm_perrow_null_quantiles.csv"); print(names(q)[1:min(12,ncol(q))])
## 95CL parse check
cl <- d[d$Error.Type %in% c("95CL"), c("Early.Error","Recent.Error","Early.Diversity")]; cat("95CL rows:", nrow(cl), " numeric Early.Error non-NA:", sum(is.finite(cl$Early.Error)), "\n"); print(head(cl,4))
