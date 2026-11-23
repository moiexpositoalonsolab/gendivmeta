#!/usr/bin/env Rscript
# analysis-filter-sensitivity.R — B1 premise audit (2026-10-25)
# Sensitivity of the clean-subset percent-change estimates to each filtering decision,
# for pi/He and AR/A. Baseline reproduces the Rmd's dfpici/dfmci construction.
# Estimators: arithmetic mean, trimmed mean (|%|<200), inverse-variance weighted mean,
# MCMCglmm intercept (Shaw-style: PaperID random effect, weak prior, mev = SE^2).
suppressPackageStartupMessages({library(dplyr); library(MCMCglmm); library(coda)})
setwd(here::here()); source("functions-gendivmeta.R")
set.seed(20261024)
d <- read.csv("Supporting Data 3 (systematic review dataset)- Final Dataset.csv") %>%
  mutate(Common.Name = ifelse(Common.Name=="maize","Maize",Common.Name))
for (v in c("Early.Sample.N","Recent.Sample.N","Gen.interval","Interval","N.Loci","Early.Error","Recent.Error")) d[[v]] <- suppressWarnings(as.numeric(d[[v]]))
d$observation <- 1:nrow(d)

base_filters <- function(x, method=TRUE, domestic=TRUE, nuclear=TRUE, extreme=TRUE) {
  if (method)   x <- x %>% filter(Statistical.Method==2)
  if (domestic) x <- x %>% filter(is.na(Domestic.Pest.Pathogen.Status))
  if (nuclear)  x <- x %>% filter(Genome=="Nuclear")
  if (extreme)  x <- x %>% filter(is.na(Extreme.Value))
  x
}
build <- function(types, he_errfilter=TRUE, ...) {
  x <- d %>% filter(Diversity.Type %in% types)
  x <- base_filters(x, ...)
  if (he_errfilter && "He" %in% types) x <- x %>% filter(Diversity.Type!="He" | Error.Type %in% c("SD","SE"))
  x
}
prep <- function(x, se_mode=c("rmd","loci"), winsor=NA, drop200=FALSE, se_lt5=FALSE) {
  se_mode <- match.arg(se_mode)
  ci <- compute_diversity_change(x)
  ci$PaperID <- x$PaperID; ci$Gen.interval <- x$Gen.interval; ci$Error.Type <- x$Error.Type
  ci$N.Loci <- x$N.Loci; ci$Early.Sample.N <- x$Early.Sample.N; ci$Recent.Sample.N <- x$Recent.Sample.N
  if (se_mode=="loci") {
    # Reported SDs are across loci: SE of the mean = SD/sqrt(L) (L = N.Loci), not SD/sqrt(individuals)
    sd_rows <- x$Error.Type=="SD" & !is.na(x$N.Loci) & x$N.Loci>0
    se_e <- ifelse(sd_rows, x$Early.Error/sqrt(x$N.Loci), x$Early.Error/sqrt(x$Early.Sample.N))
    se_r <- ifelse(sd_rows, x$Recent.Error/sqrt(x$N.Loci), x$Recent.Error/sqrt(x$Recent.Sample.N))
    se_e[x$Error.Type=="SE"] <- x$Early.Error[x$Error.Type=="SE"]; se_r[x$Error.Type=="SE"] <- x$Recent.Error[x$Error.Type=="SE"]
    se_e[x$Error.Type=="95CL"] <- (x$Early.Error[x$Error.Type=="95CL"]/2)/1.96; se_r[x$Error.Type=="95CL"] <- (x$Recent.Error[x$Error.Type=="95CL"]/2)/1.96
    se_e[!x$Error.Type %in% c("SD","SE","95CL")] <- NA; se_r[!x$Error.Type %in% c("SD","SE","95CL")] <- NA
    ci$SE.Percent.Change <- 100*sqrt(se_e^2+se_r^2)/x$Early.Diversity
  }
  if (!is.na(winsor)) ci$Percent.Change <- pmax(pmin(ci$Percent.Change, winsor), -winsor)
  if (drop200) ci <- ci[is.finite(ci$Percent.Change) & abs(ci$Percent.Change) < 200, ]
  if (se_lt5)  ci <- ci[!is.na(ci$SE.Percent.Change) & ci$SE.Percent.Change < 5, ]
  ci
}
fit <- function(ci, label, nitt=30000, burnin=5000, thin=10) {
  ok <- is.finite(ci$Percent.Change) & is.finite(ci$SE.Percent.Change) & ci$SE.Percent.Change>0
  m  <- ci[ok, ]
  arith <- mean(ci$Percent.Change, na.rm=TRUE); trim <- mean(ci$Percent.Change[abs(ci$Percent.Change)<200], na.rm=TRUE)
  w <- 1/m$SE.Percent.Change^2; wmean <- sum(w*m$Percent.Change)/sum(w); wse <- sqrt(1/sum(w))
  m$var <- m$SE.Percent.Change^2; m$y <- m$Percent.Change
  prior <- list(R=list(V=1,nu=0.002), G=list(G1=list(V=1,nu=0.002)))
  mod <- MCMCglmm(y ~ 1, random=~PaperID, data=m, mev=m$var, prior=prior, nitt=nitt, burnin=burnin, thin=thin, verbose=FALSE)
  s <- summary(mod)$solutions
  data.frame(variant=label, n_rows=nrow(ci), n_mcmc=nrow(m), n_papers=length(unique(m$PaperID)),
             arith=round(arith,2), trimmed=round(trim,2), wmean=round(wmean,2), wse=round(wse,2),
             mcmc=round(s[1,"post.mean"],2), lo=round(s[1,"l-95% CI"],2), hi=round(s[1,"u-95% CI"],2), pMCMC=signif(s[1,"pMCMC"],2),
             stringsAsFactors=FALSE)
}
res <- list()
run <- function(label, x, ...) { cat("fitting", label, "n =", nrow(x), "\n"); res[[length(res)+1]] <<- fit(prep(x, ...), label) }

## ---- pi/He ----
base <- build(c("pi","He"))
run("piHe V0 baseline (Rmd)", base)
run("piHe V1 +domestic/pest/pathogen", build(c("pi","He"), domestic=FALSE))
run("piHe V2 +non-nuclear genomes", build(c("pi","He"), nuclear=FALSE))
run("piHe V3 +Statistical.Method 1/3", build(c("pi","He"), method=FALSE))
run("piHe V4 +Extreme.Value rows", build(c("pi","He"), extreme=FALSE))
run("piHe V5 He any Error.Type (95CL kept)", build(c("pi","He"), he_errfilter=FALSE))
run("piHe V6 no filters (all pi/He rows)", build(c("pi","He"), he_errfilter=FALSE, method=FALSE, domestic=FALSE, nuclear=FALSE, extreme=FALSE))
run("piHe V7 winsorised |%|<=100", base, winsor=100)
run("piHe V8 drop |%|>200", base, drop200=TRUE)
run("piHe V9 SE<5 subset (dfpicisubset)", base, se_lt5=TRUE)
run("piHe V10 SE = SD/sqrt(N.Loci) for SD rows", base, se_mode="loci")
run("piHe V11 V10 + drop |%|>200", base, se_mode="loci", drop200=TRUE)
## ---- AR/A ----
basem <- build(c("AR","A"), he_errfilter=FALSE)
run("ARA V0 baseline (Rmd)", basem)
run("ARA V1 +domestic/pest/pathogen", build(c("AR","A"), he_errfilter=FALSE, domestic=FALSE))
run("ARA V2 +non-nuclear genomes", build(c("AR","A"), he_errfilter=FALSE, nuclear=FALSE))
run("ARA V5s Error.Type in SD/SE only (symmetry with He)", basem %>% filter(Error.Type %in% c("SD","SE")))
run("ARA V6 no filters", build(c("AR","A"), he_errfilter=FALSE, method=FALSE, domestic=FALSE, nuclear=FALSE, extreme=FALSE))
run("ARA V7 winsorised |%|<=100", basem, winsor=100)
run("ARA V8 drop |%|>200", basem, drop200=TRUE)
run("ARA V10 SE = SD/sqrt(N.Loci) for SD rows", basem, se_mode="loci")
run("ARA V12 rarefied AR only (no raw A)", basem %>% filter(Diversity.Type=="AR"))
run("ARA V13 raw A only", basem %>% filter(Diversity.Type=="A"))
out <- do.call(rbind, res)
dir.create("tmp", showWarnings=FALSE)
write.csv(out, "tmp/filter_sensitivity.csv", row.names=FALSE)
print(out, row.names=FALSE)

## ---- generation-interval stratum definitions (clean pi/He) ----
ci0 <- prep(base); ci0$Gen.interval <- base$Gen.interval
cat("\nGen.interval in clean pi/He: NA", sum(is.na(ci0$Gen.interval)), " ==0", sum(ci0$Gen.interval==0, na.rm=TRUE), " <0.1", sum(ci0$Gen.interval<0.1, na.rm=TRUE), "\n")
for (th in c(0.5, 1, 2)) cat(sprintf("rows with Gen.interval <= %g: %d (%.1f%%); exactly == %g: %d\n", th, sum(ci0$Gen.interval<=th, na.rm=TRUE), 100*mean(ci0$Gen.interval<=th, na.rm=TRUE), th, sum(ci0$Gen.interval==th, na.rm=TRUE)))
cat("quantiles of Gen.interval:", paste(round(quantile(ci0$Gen.interval, c(.1,.25,.5,.75,.9), na.rm=TRUE),2), collapse=" "), "\n")
