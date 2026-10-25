## analysis-b4-tests.R  -- premise audit B4 (per-study tests and direction counts)
## Run from gendivmeta/:  /usr/local/bin/Rscript analysis-b4-tests.R
## Reads: tmp/dfpici.csv, tmp/dfmci.csv, Supporting Data 3 CSV, nullgeneticloss/tmp/smm_tail_species.csv
## Writes: tmp/b4_tests.csv  (tidy: block, quantity, value, note); log printed to stdout.
## Recomputes every count in main-text-full.md / Text S2-S3 that rests on per-study tests or sign tests,
## and adds: t vs normal, Holm, BH, paper-clustered sign tests, strata trend, Red List variants, Text S3 power.
suppressPackageStartupMessages({ library(dplyr); library(lme4) })
set.seed(20261025)
out <- list()
add <- function(block, quantity, value, note = "") {
  out[[length(out) + 1]] <<- data.frame(block = block, quantity = quantity, value = as.character(value), note = note)
  cat(sprintf("[%s] %s = %s %s\n", block, quantity, as.character(value), note))
}
fp <- function(x) signif(x, 3)

d  <- read.csv("Supporting Data 3 (systematic review dataset)- Final Dataset.csv", stringsAsFactors = FALSE)
for (cc in c("HedgesG", "HedgesG.err", "Gen.interval", "Early.Sample.N", "Recent.Sample.N", "N.Loci"))
  d[[cc]] <- suppressWarnings(as.numeric(d[[cc]]))
d$observation <- seq_len(nrow(d))
pi_ <- read.csv("tmp/dfpici.csv", stringsAsFactors = FALSE)
ar_ <- read.csv("tmp/dfmci.csv",  stringsAsFactors = FALSE)

## ------------------------------------------------------------------ 0. data checks
add("data", "n_all_rows", nrow(d)); add("data", "n_pi_He_clean", nrow(pi_)); add("data", "n_AR_A_clean", nrow(ar_))
add("data", "HedgesG_zero_all", sum(d$HedgesG == 0, na.rm = TRUE)); add("data", "HedgesG_NA_all", sum(is.na(d$HedgesG)))
add("data", "HedgesG_zero_piHe_clean", sum(pi_$HedgesG == 0, na.rm = TRUE)); add("data", "HedgesG_NA_piHe_clean", sum(is.na(pi_$HedgesG)))
add("data", "PctChange_zero_or_NA_piHe_clean", sum(is.na(pi_$Percent.Change) | pi_$Percent.Change == 0))
add("data", "n_papers_piHe_clean", length(unique(pi_$PaperID))); add("data", "n_species_piHe_clean", length(unique(pi_$Binomen.rotl)))
add("data", "n_species_ARA_clean", length(unique(ar_$Binomen.rotl)))
add("data", "HedgesG.se == sqrt(HedgesG.err) (piHe clean, max abs diff)", signif(max(abs(pi_$HedgesG.se - sqrt(pi_$HedgesG.err)), na.rm = TRUE), 3))
## main text: "n=916 pi for 323 species" and "25 of 916 ... (3%; 323 species)"
add("data", "n_species_piHe_clean (main text says 323)", length(unique(pi_$Binomen.rotl)),
    "== 323 only if species == Binomen.rotl; the 25 significant obs come from fewer species (see below)")

## ------------------------------------------------------------------ 1. per-study tests (g / sqrt(err))
tests <- function(df, label) {
  z <- df$HedgesG / sqrt(df$HedgesG.err)
  p_norm <- 2 * pnorm(-abs(z))
  p_norm[is.na(p_norm)] <- 1
  stored <- df$pvalue; stored[is.na(stored)] <- 1
  add(label, "n", nrow(df))
  add(label, "stored pvalue reproduced from g/sqrt(err) (max abs diff)", signif(max(abs(p_norm - stored)), 3))
  n1 <- as.numeric(df$Early.Sample.N); n2 <- as.numeric(df$Recent.Sample.N)
  ## t on df = ES-n1+n2-2 using individual n as in the Rmd's pvalueconservative (which is individuals, not per-locus)
  p_t <- 2 * pt(-abs(z), n1 + n2 - 2); p_t[is.na(p_t)] <- 1
  ## t with per-locus df ~ N.Loci*2-2 (the n used in err)
  L <- as.numeric(df$N.Loci); p_tL <- 2 * pt(-abs(z), pmax(2 * L - 2, 1)); p_tL[is.na(p_tL)] <- 1
  sg <- sign(df$Percent.Change); sgg <- sign(df$HedgesG)
  cnt <- function(sig, nm) {
    dec_pc <- sum(sig & sg < 0, na.rm = TRUE); inc_pc <- sum(sig & sg > 0, na.rm = TRUE)
    dec_g  <- sum(sig & sgg < 0, na.rm = TRUE); inc_g <- sum(sig & sgg > 0, na.rm = TRUE)
    bp <- function(a, b) if (a + b > 0) binom.test(a, a + b)$p.value else NA
    add(label, paste0(nm, ": n sig"), sum(sig), "")
    add(label, paste0(nm, ": declines/increases by sign of %change"), paste(dec_pc, inc_pc, sep = "/"), paste0("two-sided binom P=", fp(bp(dec_pc, inc_pc))))
    add(label, paste0(nm, ": declines/increases by sign of g"), paste(dec_g, inc_g, sep = "/"), paste0("two-sided binom P=", fp(bp(dec_g, inc_g))))
    add(label, paste0(nm, ": sig rows with sign(g) != sign(%change)"), sum(sig & !is.na(sg) & !is.na(sgg) & sg != sgg), "")
    add(label, paste0(nm, ": sig rows with %change NA/0 (dropped by Rmd colour)"), sum(sig & (is.na(sg) | sg == 0)), "")
  }
  m <- nrow(df)
  cnt(p_norm < 0.05 / m, "Bonferroni normal (Rmd)")
  cnt(p_norm < 0.05 / sum(!is.na(df$HedgesG) & df$HedgesG != 0), "Bonferroni normal, m = non-zero g rows")
  cnt(p_t < 0.05 / m, "Bonferroni t (df = n1+n2-2, individuals)")
  cnt(p_tL < 0.05 / m, "Bonferroni t (df = 2L-2, loci)")
  cnt(p.adjust(p_norm, "holm") < 0.05, "Holm normal")
  cnt(p.adjust(p_norm, "BH") < 0.05, "BH 5% normal")
  cnt(p.adjust(p_norm, "BY") < 0.05, "BY 5% normal (arbitrary dependence)")
  cnt(p_norm < 0.05, "nominal P<0.05 normal")
  cnt(p_t < 0.05, "nominal P<0.05 t (individual df)")
  ## expected number of nominal hits under global null (uniform p): 0.05*m ; excess
  add(label, "nominal hits expected under global null", 0.05 * m)
  add(label, "pi0 (Storey, lambda=0.5) estimated null proportion", round(min(1, mean(p_norm > 0.5) / 0.5), 3),
      "(share of P>0.5 / 0.5; <1 means some real effects or sign-symmetric overdispersion)")
  ## %-change-based test using the studies' own reported errors (a different, not-identical question)
  zp <- df$Percent.Change / df$SE.Percent.Change; pp <- 2 * pnorm(-abs(zp)); pp[is.na(pp)] <- 1
  cnt(pp < 0.05 / m, "Bonferroni normal on %change/SE.Percent.Change (reported errors)")
  cnt(p.adjust(pp, "BH") < 0.05, "BH 5% on %change/SE.Percent.Change")
  add(label, "overlap Bonferroni(g) & Bonferroni(%change)", sum(p_norm < 0.05 / m & pp < 0.05 / m), "")
  add(label, "SD of z (g/sqrt(err)); 1 if sampling-only", round(sd(z, na.rm = TRUE), 2),
      "robust: MAD-based sd of z = round(mad(z),2) below")
  add(label, "MAD-sd of z", round(mad(z, na.rm = TRUE), 2))
  add(label, "SD of %change/SE.Percent.Change (trim |z|<50)", round(sd(zp[is.finite(zp) & abs(zp) < 50]), 2))
  ## cluster structure of the significant set
  sigidx <- which(p_norm < 0.05 / m)
  add(label, "Bonferroni(g) hits: n papers", length(unique(df$PaperID[sigidx])), "")
  add(label, "Bonferroni(g) hits: n species", length(unique(df$Binomen.rotl[sigidx])), "")
  if (length(sigidx)) {
    tab <- df[sigidx, ] %>% mutate(dir = sign(Percent.Change)) %>% group_by(PaperID) %>%
      summarise(dec = sum(dir < 0), inc = sum(dir > 0), .groups = "drop")
    add(label, "hits per paper: max", max(tab$dec + tab$inc))
    add(label, "papers with >=1 hit: declines-only / increases-only / mixed",
        paste(sum(tab$dec > 0 & tab$inc == 0), sum(tab$inc > 0 & tab$dec == 0), sum(tab$dec > 0 & tab$inc > 0), sep = "/"),
        paste0("paper-level binom P (decline-only vs inc-only)=",
               fp(if (sum(tab$dec > 0 & tab$inc == 0) + sum(tab$inc > 0 & tab$dec == 0) > 0)
                    binom.test(sum(tab$dec > 0 & tab$inc == 0), sum(tab$dec > 0 & tab$inc == 0) + sum(tab$inc > 0 & tab$dec == 0))$p.value else NA)))
  }
  invisible(list(z = z, p = p_norm))
}
r_pi <- tests(pi_, "B4a_piHe_916")
r_ar <- tests(ar_, "B4b_ARA_785")

## all 4,023 rows
dall <- d
dall$z <- dall$HedgesG / sqrt(dall$HedgesG.err); dall$p <- 2 * pnorm(-abs(dall$z)); dall$p[is.na(dall$p)] <- 1
m <- nrow(dall)
sigA <- dall$p < 0.05 / m
add("B4c_all_4023", "Bonferroni normal n sig", sum(sigA))
add("B4c_all_4023", "declines/increases by sign of g", paste(sum(sigA & dall$HedgesG < 0), sum(sigA & dall$HedgesG > 0), sep = "/"),
    paste0("binom P=", fp(binom.test(sum(sigA & dall$HedgesG < 0), sum(sigA))$p.value)))
add("B4c_all_4023", "BH 5% n sig / dec / inc", paste(sum(p.adjust(dall$p, "BH") < 0.05), sum(p.adjust(dall$p, "BH") < 0.05 & dall$HedgesG < 0), sum(p.adjust(dall$p, "BH") < 0.05 & dall$HedgesG > 0), sep = "/"))
add("B4c_all_4023", "sig hits by metric (Diversity.Type) top", paste(names(sort(table(dall$Diversity.Type[sigA]), decreasing = TRUE))[1:4], sort(table(dall$Diversity.Type[sigA]), decreasing = TRUE)[1:4], collapse = "; "))

## ------------------------------------------------------------------ 2. sign tests (g, all 4,023 rows)
ok <- !is.na(d$HedgesG) & d$HedgesG != 0
neg <- d$HedgesG[ok] < 0
bt <- binom.test(sum(neg), sum(ok))
add("B4d_sign_all", "non-zero g rows", sum(ok)); add("B4d_sign_all", "negative", sum(neg)); add("B4d_sign_all", "pct negative", round(100 * mean(neg), 2))
add("B4d_sign_all", "two-sided binom P (row level, ignores clustering)", fp(bt$p.value))
add("B4d_sign_all", "zeros counted as non-negative: pct / P", paste(round(100 * sum(d$HedgesG < 0, na.rm = TRUE) / sum(!is.na(d$HedgesG)), 2),
    fp(binom.test(sum(d$HedgesG < 0, na.rm = TRUE), sum(!is.na(d$HedgesG)))$p.value)), "zeros are not 'increases'; this variant treats them as such")
dd <- d[ok, ]; dd$neg <- as.integer(dd$HedgesG < 0)
add("B4d_sign_all", "n papers / species among non-zero rows", paste(length(unique(dd$PaperID)), length(unique(dd$Binomen.rotl)), sep = "/"))
add("B4d_sign_all", "rows per paper: median / max / top-paper share", paste(median(table(dd$PaperID)), max(table(dd$PaperID)), round(max(table(dd$PaperID)) / nrow(dd), 3), sep = "/"))
## by paper (majority sign) and species (mean g)
pp <- dd %>% group_by(PaperID) %>% summarise(fneg = mean(neg), n = n(), .groups = "drop")
bp <- binom.test(sum(pp$fneg > 0.5), sum(pp$fneg != 0.5))
add("B4d_sign_all", "papers majority-negative", paste0(sum(pp$fneg > 0.5), "/", sum(pp$fneg != 0.5), " = ", round(100 * bp$estimate, 1), "%"), paste0("P=", fp(bp$p.value), " (ties excluded: ", sum(pp$fneg == 0.5), ")"))
add("B4d_sign_all", "paper-level mean of fraction negative", round(100 * mean(pp$fneg), 2), paste0("t-test vs 50: P=", fp(t.test(pp$fneg, mu = 0.5)$p.value)))
ps <- dd %>% group_by(Binomen.rotl) %>% summarise(mg = mean(HedgesG), fneg = mean(neg), n = n(), .groups = "drop")
bs <- binom.test(sum(ps$mg < 0), nrow(ps))
add("B4d_sign_all", "species mean g < 0", paste0(sum(ps$mg < 0), "/", nrow(ps), " = ", round(100 * bs$estimate, 1), "%"), paste0("P=", fp(bs$p.value)))
add("B4d_sign_all", "species-level: fraction-negative majority", paste0(sum(ps$fneg > .5), "/", sum(ps$fneg != .5)), paste0("P=", fp(binom.test(sum(ps$fneg > .5), sum(ps$fneg != .5))$p.value)))
## paper-clustered tests
## (i) sign-flip permutation at the paper level (whole paper flips): stat = pooled fraction negative
perm_paper <- function(df, B = 20000) {
  ids <- split(df$neg, df$PaperID); obs <- mean(df$neg); N <- nrow(df)
  s <- vapply(ids, function(v) c(sum(v), length(v)), numeric(2))
  stat <- replicate(B, { f <- rbinom(ncol(s), 1, .5) == 1; sum(ifelse(f, s[2, ] - s[1, ], s[1, ])) / N })
  c(obs = obs, p = (1 + sum(abs(stat - .5) >= abs(obs - .5))) / (B + 1))
}
pm <- perm_paper(dd)
add("B4d_sign_all", "row-level pct negative, paper-flip permutation P", fp(pm["p"]), "clustered null: each paper's signs flip together")
## (ii) cluster bootstrap CI for pct negative
bootCI <- function(df, B = 4000) {
  ids <- split(df$neg, df$PaperID); k <- length(ids)
  v <- replicate(B, { s <- sample(k, k, TRUE); x <- unlist(ids[s]); mean(x) })
  quantile(v, c(.025, .975))
}
bc <- bootCI(dd)
add("B4d_sign_all", "paper-cluster bootstrap 95% CI of pct negative", paste(round(100 * bc, 1), collapse = "-"))
## (iii) GLMM with paper random intercept
gm <- try(glmer(neg ~ 1 + (1 | PaperID), data = dd, family = binomial, nAGQ = 1), silent = TRUE)
if (!inherits(gm, "try-error")) {
  est <- fixef(gm)[1]; se <- sqrt(vcov(gm)[1, 1])
  add("B4d_sign_all", "GLMM(paper RE) intercept P(neg)", round(plogis(est), 4), paste0("Wald P=", fp(2 * pnorm(-abs(est / se))), "; paper SD (logit)=", round(attr(VarCorr(gm)$PaperID, "stddev"), 3)))
  gm2 <- try(glmer(neg ~ 1 + (1 | Binomen.rotl) + (1 | PaperID), data = dd, family = binomial), silent = TRUE)
  if (!inherits(gm2, "try-error")) { est <- fixef(gm2)[1]; se <- sqrt(vcov(gm2)[1, 1])
    add("B4d_sign_all", "GLMM(paper + species RE) intercept P(neg)", round(plogis(est), 4), paste0("Wald P=", fp(2 * pnorm(-abs(est / se))))) }
}
## design effect
icc_dat <- dd %>% group_by(PaperID) %>% summarise(n = n(), k = sum(neg), .groups = "drop")
add("B4d_sign_all", "paper-cluster-robust SE of pct negative (ratio-estimator)", {
  p <- sum(icc_dat$k) / sum(icc_dat$n); nb <- nrow(icc_dat); nbar <- mean(icc_dat$n)
  se <- sqrt(sum((icc_dat$k - p * icc_dat$n)^2) * nb / (nb - 1)) / sum(icc_dat$n)
  paste0(round(100 * se, 2), "% -> z=", round((p - .5) / se, 2), ", P=", fp(2 * pnorm(-abs((p - .5) / se))))
})
## clean subsets (percent change sign)
sgn_tests <- function(df, label) {
  x <- df[!is.na(df$Percent.Change) & df$Percent.Change != 0, ]; x$neg <- as.integer(x$Percent.Change < 0)
  b <- binom.test(sum(x$neg), nrow(x))
  pm <- perm_paper(x, 10000)
  gp <- x %>% group_by(PaperID) %>% summarise(f = mean(neg), .groups = "drop")
  add(label, "pct negative (%change<0), non-zero rows", paste0(sum(x$neg), "/", nrow(x), " = ", round(100 * mean(x$neg), 1), "%"), paste0("row P=", fp(b$p.value), "; paper-flip perm P=", fp(pm["p"])))
  add(label, "papers majority negative", paste0(sum(gp$f > .5), "/", sum(gp$f != .5)), paste0("P=", fp(binom.test(sum(gp$f > .5), sum(gp$f != .5))$p.value)))
  sp <- x %>% group_by(Binomen.rotl) %>% summarise(m = median(Percent.Change), f = mean(neg), .groups = "drop")
  add(label, "species median %change<0", paste0(sum(sp$m < 0), "/", nrow(sp)), paste0("P=", fp(binom.test(sum(sp$m < 0), nrow(sp))$p.value)))
  ## sign of g (same rows)
  y <- df[!is.na(df$HedgesG) & df$HedgesG != 0, ]
  add(label, "pct negative by sign of g", paste0(sum(y$HedgesG < 0), "/", nrow(y), " = ", round(100 * mean(y$HedgesG < 0), 1), "%"), paste0("P=", fp(binom.test(sum(y$HedgesG < 0), nrow(y))$p.value)))
  add(label, "rows where sign(g) != sign(%change) (both non-zero)", sum(sign(df$HedgesG) * sign(df$Percent.Change) < 0, na.rm = TRUE))
}
sgn_tests(pi_, "B4e_sign_piHe_clean"); sgn_tests(ar_, "B4f_sign_ARA_clean")

## ------------------------------------------------------------------ 3. generation strata
st <- function(lo, hi) {
  s <- ok & !is.na(d$Gen.interval) & d$Gen.interval > lo & d$Gen.interval <= hi
  x <- dd[!is.na(dd$Gen.interval) & dd$Gen.interval > lo & dd$Gen.interval <= hi, ]
  b <- binom.test(sum(x$neg), nrow(x)); pm <- perm_paper(x, 10000)
  gp <- x %>% group_by(PaperID) %>% summarise(f = mean(neg), .groups = "drop")
  c(n = nrow(x), pct = round(100 * mean(x$neg), 1), P_row = fp(b$p.value), P_paperflip = fp(pm["p"]),
    n_papers = length(unique(x$PaperID)), n_species = length(unique(x$Binomen.rotl)),
    paper_majority = paste0(sum(gp$f > .5), "/", sum(gp$f != .5)),
    P_paper_majority = fp(binom.test(sum(gp$f > .5), sum(gp$f != .5))$p.value))
}
bins <- list(c(-Inf, 1), c(1, 2), c(2, 5), c(5, 10), c(10, Inf))
nms <- c("<=1", "1-2", "2-5", "5-10", ">10")
sm <- do.call(rbind, lapply(seq_along(bins), function(i) st(bins[[i]][1], bins[[i]][2])))
rownames(sm) <- nms
print(sm)
for (i in seq_along(nms)) add("B4g_strata", paste0("gen ", nms[i]), paste(colnames(sm), sm[i, ], sep = "=", collapse = "; "))
add("B4g_strata", "n rows with Gen.interval NA among non-zero g", sum(is.na(dd$Gen.interval)))
## Bonferroni across the 5 strata
add("B4g_strata", "Bonferroni threshold across 5 strata", 0.01, "strata P_row below it: see table above (1-2 gen P=0.04 does not survive)")
## trend: logistic on log10 gen interval with paper RE, and Cochran-Armitage like
dd$lg <- log10(dd$Gen.interval)
dg <- dd[is.finite(dd$lg), ]
g3 <- try(glmer(neg ~ scale(lg) + (1 | PaperID), data = dg, family = binomial), silent = TRUE)
if (!inherits(g3, "try-error")) { co <- summary(g3)$coefficients["scale(lg)", ]
  add("B4g_strata", "GLMM paper RE: slope of P(neg) per SD log10 gen interval", round(co[1], 3), paste0("Wald P=", fp(co[4]))) }
g4 <- glm(neg ~ scale(lg), data = dg, family = binomial)
add("B4g_strata", "GLM no RE: slope per SD log10 gen", round(coef(g4)[2], 3), paste0("P=", fp(summary(g4)$coefficients[2, 4])))
## is the >10 stratum dominated by a few papers? leave-one-paper-out min/max pct negative
x10 <- dd[!is.na(dd$Gen.interval) & dd$Gen.interval > 10, ]
loo <- sapply(unique(x10$PaperID), function(p) mean(x10$neg[x10$PaperID != p]))
add("B4g_strata", ">10 gen leave-one-paper-out pct negative range", paste(round(100 * range(loo), 1), collapse = "-"))
add("B4g_strata", ">10 gen top-3 paper shares", paste(round(head(sort(table(x10$PaperID), decreasing = TRUE), 3) / nrow(x10), 3), collapse = ","))
## ties: |g| tiny rows. restrict to |z|>1 rows
x1 <- dd[abs(dd$HedgesG / sqrt(dd$HedgesG.err)) > 1, ]
add("B4g_strata", "sign test restricted to |z|>1 rows (n, pct neg)", paste0(nrow(x1), ", ", round(100 * mean(x1$neg), 1), "%"), paste0("P=", fp(binom.test(sum(x1$neg), nrow(x1))$p.value)))
x2 <- dd[abs(dd$HedgesG / sqrt(dd$HedgesG.err)) <= 1, ]
add("B4g_strata", "sign test |z|<=1 rows (n, pct neg)", paste0(nrow(x2), ", ", round(100 * mean(x2$neg), 1), "%"), paste0("P=", fp(binom.test(sum(x2$neg), nrow(x2))$p.value)))

## ------------------------------------------------------------------ 4. beyond-null AND significant counts
ts <- read.csv("nullgeneticloss/tmp/smm_tail_species.csv", stringsAsFactors = FALSE)
ts <- ts[ts$bonferroni_significant %in% c(TRUE, "TRUE"), ]
for (t in unique(ts$tail)) add("B4h_beyond_null", paste0(t, ": obs / species"), paste(sum(ts$tail == t), length(unique(ts$Binomen.rotl[ts$tail == t])), sep = " / "))
add("B4h_beyond_null", "species in both lists", length(intersect(ts$Binomen.rotl[ts$tail == "decline_beyond_null"], ts$Binomen.rotl[ts$tail == "increase_beyond_null"])))
add("B4h_beyond_null", "sig hits among those: sign(%change) agrees with tail", with(ts, sum((tail == "decline_beyond_null" & Percent.Change < 0) | (tail == "increase_beyond_null" & Percent.Change > 0))))
add("B4h_beyond_null", "of 25 Bonferroni hits (14/11): not beyond the 5%/95% null (n)", 25 - nrow(ts), "")
kk <- read.csv("nullgeneticloss/tmp/smm_tail_species.csv", stringsAsFactors = FALSE)
k1 <- kk[grepl("Strigops", kk$Binomen.rotl), ]
for (i in seq_len(nrow(k1))) add("B4h_beyond_null", paste0("kakapo row ", i), paste0("pct=", round(k1$Percent.Change[i], 1), "; q05=", round(k1$null_q05[i], 2), "; bonf=", k1$bonferroni_significant[i], "; gen=", k1$Gen.interval[i], "; n=", k1$Early.Sample.N[i], "/", k1$Recent.Sample.N[i], "; L=", k1$N.Loci[i]))
kp <- pi_[grepl("Strigops", pi_$Binomen.rotl), c("Percent.Change", "HedgesG", "HedgesG.err", "pvalue", "SE.Percent.Change", "N.Loci")]
kp$z <- kp$HedgesG / sqrt(kp$HedgesG.err); kp$p_bonf_threshold <- 0.05 / nrow(pi_); kp$z_pct <- kp$Percent.Change / kp$SE.Percent.Change
for (i in seq_len(nrow(kp))) add("B4h_beyond_null", paste0("kakapo dfpici row ", i), paste(names(kp), signif(unlist(kp[i, ]), 3), sep = "=", collapse = "; "))
add("B4h_beyond_null", "Bonferroni z threshold (m=916, two-sided)", round(qnorm(1 - 0.05 / 916 / 2), 3))
## all-rows tails statement (24% vs 16%): expected under null is 5% each -> binomial vs 5%
add("B4h_beyond_null", "892 rows: 217 below q05, 140 above q95 vs expected 44.6 each", paste0("binom P below=", fp(binom.test(217, 892, .05)$p.value), "; above=", fp(binom.test(140, 892, .05)$p.value)),
    "treats rows as independent; clustering by paper inflates both")
## paper-clustered version of the tails
tails <- read.csv("nullgeneticloss/tmp/smm_tail_species.csv", stringsAsFactors = FALSE)
q <- read.csv("nullgeneticloss/tmp/smm_perrow_null_quantiles.csv", stringsAsFactors = FALSE)
xx <- pi_ %>% left_join(d[, c("observation", "RowID", "Diversity.Type", "Red.List.status")], by = "observation") %>%
  mutate(RowID = as.character(RowID)) %>% inner_join(q[, c("RowID", "q05", "q95")] %>% mutate(RowID = as.character(RowID)), by = "RowID") %>%
  filter(Diversity.Type == "He", is.finite(Percent.Change))
xx$lo <- xx$Percent.Change < xx$q05; xx$hi <- xx$Percent.Change > xx$q95
add("B4h_beyond_null", "He rows with null (recomputed)", nrow(xx)); add("B4h_beyond_null", "below q05 / above q95 recomputed", paste(sum(xx$lo), sum(xx$hi), sep = " / "))
ppt <- xx %>% group_by(PaperID) %>% summarise(lo = mean(lo), hi = mean(hi), n = n(), .groups = "drop")
add("B4h_beyond_null", "papers (He): mean of paper-level share below q05 / above q95", paste(round(100 * mean(ppt$lo), 1), round(100 * mean(ppt$hi), 1), sep = " / "), paste0("n papers=", nrow(ppt)))
add("B4h_beyond_null", "papers: more lower exceedances than upper / reverse / tie", paste(sum(ppt$lo > ppt$hi), sum(ppt$lo < ppt$hi), sum(ppt$lo == ppt$hi), sep = " / "),
    paste0("sign test P=", fp(binom.test(sum(ppt$lo > ppt$hi), sum(ppt$lo != ppt$hi))$p.value)))
xx$lb <- xx$lo - xx$hi
pf <- function(df, B = 10000) { s <- tapply(df$lb, df$PaperID, sum); obs <- sum(s)
  stat <- replicate(B, sum(s * sample(c(-1, 1), length(s), TRUE))); (1 + sum(abs(stat) >= abs(obs))) / (B + 1) }
add("B4h_beyond_null", "paper-flip permutation P: (n below - n above) = 0", fp(pf(xx)), paste0("observed difference = ", sum(xx$lb)))
xx$gb <- cut(xx$Gen.interval, c(-Inf, 1, Inf), labels = c("<=1", ">1"))
for (g in c("<=1", ">1")) { z <- xx[xx$gb == g, ]; add("B4h_beyond_null", paste0("gen ", g, ": below/above"), paste0(sum(z$lo), "/", sum(z$hi), " of ", nrow(z)), paste0("row binom P=", fp(binom.test(sum(z$lo), sum(z$lo) + sum(z$hi))$p.value), "; paper-flip P=", fp(pf(z)))) }

## ------------------------------------------------------------------ 5. Red List
rl <- pi_ %>% left_join(d[, c("observation", "Red.List.status")], by = "observation")
add("B4i_redlist", "Red.List.status table (piHe clean)", paste(names(table(rl$Red.List.status, useNA = "a")), table(rl$Red.List.status, useNA = "a"), sep = "=", collapse = ", "))
rl$dec <- as.numeric(rl$pvalue_color == -1); rl$inc <- as.numeric(rl$pvalue_color == 1); rl$anysig <- as.numeric(rl$pvalue_color != 0)
ft <- function(y, x, lab) { t <- table(factor(y, 0:1), factor(x, c(FALSE, TRUE))); f <- fisher.test(t)
  add("B4i_redlist", lab, paste0("OR=", round(f$estimate, 2), " P=", signif(f$p.value, 3), " CI ", paste(round(f$conf.int, 2), collapse = "-")), paste0("table rows(y=0/1) x cols(F/T): ", paste(t, collapse = ","))) }
ft(rl$dec, !(rl$Red.List.status %in% c("LC", "DD")), "Rmd definition: declines vs {not LC/DD, INCLUDES NA=unassessed}")
ft(rl$inc, !(rl$Red.List.status %in% c("LC", "DD")), "Rmd definition: increases")
ft(rl$anysig, !(rl$Red.List.status %in% c("LC", "DD")), "Rmd definition: any significant")
add("B4i_redlist", "'Red List' group size in Rmd definition / of which NA (unassessed)", paste(sum(!(rl$Red.List.status %in% c("LC", "DD"))), sum(is.na(rl$Red.List.status)), sep = " / "))
as_ <- rl[!is.na(rl$Red.List.status) & rl$Red.List.status != "DD", ]
add("B4i_redlist", "assessed (non-DD) rows / threatened (VU,EN,CR,EX) / NT / LC", paste(nrow(as_), sum(as_$Red.List.status %in% c("VU", "EN", "CR", "EX")), sum(as_$Red.List.status == "NT"), sum(as_$Red.List.status == "LC"), sep = " / "))
ft(as_$dec, as_$Red.List.status %in% c("VU", "EN", "CR", "EX"), "assessed only: declines vs threatened(VU/EN/CR/EX) [vs LC+NT]")
ft(as_$inc, as_$Red.List.status %in% c("VU", "EN", "CR", "EX"), "assessed only: increases vs threatened")
ft(as_$anysig, as_$Red.List.status %in% c("VU", "EN", "CR", "EX"), "assessed only: any significant vs threatened")
a2 <- as_[as_$Red.List.status != "NT", ]
ft(a2$dec, a2$Red.List.status %in% c("VU", "EN", "CR", "EX"), "threatened vs LC only: declines")
ft(a2$anysig, a2$Red.List.status %in% c("VU", "EN", "CR", "EX"), "threatened vs LC only: any significant")
ft(rl$anysig, !is.na(rl$Red.List.status), "assessed vs unassessed(NA): any significant")
## Red-list at the 'direction' level: sign test of % change by status
for (g in list(c("CR", "EN", "VU", "EX"), "LC")) { z <- rl[rl$Red.List.status %in% g & !is.na(rl$Percent.Change) & rl$Percent.Change != 0, ]
  add("B4i_redlist", paste0("pct negative %change, status ", paste(g, collapse = "/")), paste0(sum(z$Percent.Change < 0), "/", nrow(z), " = ", round(100 * mean(z$Percent.Change < 0), 1), "%"), paste0("P=", fp(binom.test(sum(z$Percent.Change < 0), nrow(z))$p.value))) }
## species/paper clustering of the 14 decline hits
add("B4i_redlist", "14 declines: papers / species", paste(length(unique(rl$PaperID[rl$dec == 1])), length(unique(rl$Binomen.rotl[rl$dec == 1])), sep = " / "))
## power: with 14 events, smallest OR detectable at P<.05 for 475/441 split
add("B4i_redlist", "Fisher power, 14 events, 52% exposed, true OR 3.5 (sim 4000)", {
  p1 <- 0.52; n <- 916; ev <- 14
  hits <- replicate(4000, { e <- rbinom(1, 1, 1); x <- rbinom(n, 1, p1); pr <- plogis(qlogis(14 / 916 * 0.7) + log(3.5) * x); y <- rbinom(n, 1, pr)
    if (sum(y) < 2) NA else fisher.test(table(factor(y, 0:1), factor(x, 0:1)))$p.value < 0.05 })
  round(mean(hits, na.rm = TRUE), 2) }, "(approximate; base rate set so mean events ~ 14)")

## ------------------------------------------------------------------ 6. Text S3
pp3 <- pi_ %>% mutate(col = pvalue_color) %>% group_by(Binomen.rotl) %>%
  summarise(n_obs = n(), n_pap = length(unique(PaperID)), nsig = sum(abs(col)), npos = sum(col > 0), nneg = sum(col < 0), .groups = "drop")
add("B4j_S3", "species with >=1 sig hit", sum(pp3$nsig >= 1)); add("B4j_S3", "species with >=2 sig hits", sum(pp3$nsig >= 2))
add("B4j_S3", "species with >=1 hit that also have >=2 observations", sum(pp3$nsig >= 1 & pp3$n_obs >= 2))
add("B4j_S3", "species with >=1 hit that have >=2 papers", sum(pp3$nsig >= 1 & pp3$n_pap >= 2))
t3 <- pp3[pp3$nsig >= 1, ]
t3$p <- mapply(function(k, n) binom.test(k, n)$p.value, t3$npos, t3$nsig)
add("B4j_S3", "S3 as coded: n species tested / rejecting 50/50 (P<.05)", paste(nrow(t3), sum(t3$p < .05), sep = " / "), "[the Rmd text says 13 / 0]")
add("B4j_S3", "n tested with nsig==1 (cannot reject by construction)", sum(t3$nsig == 1))
add("B4j_S3", "n tested with nsig>=2; min attainable P for nsig=2,3,4,5,6", paste(round(sapply(2:6, function(k) binom.test(k, k)$p.value), 4), collapse = ","), "unanimous-direction P")
add("B4j_S3", "species tested with unanimous direction (npos==0 or nneg==0) among nsig>=2", sum(t3$nsig >= 2 & (t3$npos == 0 | t3$nneg == 0)), "of nsig>=2: " )
add("B4j_S3", "species with nsig>=2 count", sum(t3$nsig >= 2))
## better concordance test on ALL rows (not just significant): species with >=2 rows: pairwise sign agreement vs permutation
conc <- function(df, key, B = 5000, within_paper_excl = FALSE) {
  df <- df[!is.na(df$Percent.Change) & df$Percent.Change != 0, ]
  df$s <- sign(df$Percent.Change)
  tab <- split(df, df[[key]]); tab <- tab[sapply(tab, nrow) >= 2]
  stat <- function(lst) { agree <- 0; tot <- 0
    for (x in lst) { n <- length(x$s); pos <- sum(x$s > 0); agree <- agree + choose(pos, 2) + choose(n - pos, 2); tot <- tot + choose(n, 2) }
    agree / tot }
  obs <- stat(tab)
  ## permutation: shuffle signs across all rows in the pool (breaks species structure)
  pool <- df$s; sizes <- sapply(tab, nrow); idx <- unlist(lapply(tab, function(x) seq_len(nrow(x))))
  rows <- unlist(lapply(tab, function(x) which(df[[key]] == x[[key]][1])))
  sp <- lapply(tab, function(x) x$s)
  allS <- unlist(sp)
  null <- replicate(B, { sh <- sample(allS); k <- 0; out <- list(); pos <- 0
    for (n in sizes) { out[[length(out) + 1]] <- list(s = sh[(k + 1):(k + n)]); k <- k + n }
    stat(out) })
  c(n_groups = length(tab), obs_agree = round(obs, 3), null_mean = round(mean(null), 3), P = (1 + sum(null >= obs)) / (B + 1))
}
cs <- conc(pi_, "Binomen.rotl", 3000)
add("B4j_S3", "pairwise sign concordance among rows of same species (clean pi/He, all rows)", paste(names(cs), cs, sep = "=", collapse = "; "), "perm over species labels")
cp <- conc(pi_, "PaperID", 3000)
add("B4j_S3", "pairwise sign concordance among rows of same PAPER", paste(names(cp), cp, sep = "=", collapse = "; "), "perm over paper labels; same-paper rows are not independent populations")
## species concordance excluding same-paper pairs: rows from different papers only
cross <- function(df, B = 3000) {
  df <- df[!is.na(df$Percent.Change) & df$Percent.Change != 0, ]; df$s <- sign(df$Percent.Change)
  sp <- split(df, df$Binomen.rotl)
  pr <- function(x, sh = x$s) { n <- nrow(x); a <- 0; t <- 0
    for (i in 1:(n - 1)) for (j in (i + 1):n) if (x$PaperID[i] != x$PaperID[j]) { t <- t + 1; a <- a + (sh[i] == sh[j]) }
    c(a, t) }
  sp <- sp[sapply(sp, function(x) length(unique(x$PaperID)) >= 2)]
  ob <- Reduce(`+`, lapply(sp, pr)); obs <- ob[1] / ob[2]
  ## permute signs across rows within the pooled set of these species, keeping species/paper labels
  all <- do.call(rbind, sp)
  null <- replicate(B, { sh <- sample(all$s); k <- 0; tot <- c(0, 0)
    for (x in sp) { n <- nrow(x); tot <- tot + pr(x, sh[(k + 1):(k + n)]); k <- k + n }; tot[1] / tot[2] })
  c(n_species = length(sp), n_pairs = ob[2], obs_agree = round(obs, 3), null_mean = round(mean(null), 3), P = (1 + sum(null >= obs)) / (B + 1))
}
cc <- cross(pi_, 1000)
add("B4j_S3", "species concordance, CROSS-PAPER pairs only (clean pi/He)", paste(names(cc), cc, sep = "=", collapse = "; "))

## ------------------------------------------------------------------ 7. P-value inflation / QQ
z <- pi_$HedgesG / sqrt(pi_$HedgesG.err); p <- 2 * pnorm(-abs(z)); p[is.na(p)] <- 1
add("B4k_QQ", "lambda_GC (median chi2 / 0.456), g/sqrt(err), piHe", round(median(z^2, na.rm = TRUE) / qchisq(.5, 1), 3), "1 = no inflation")
zr <- z[is.finite(z)]
add("B4k_QQ", "lambda_GC restricted to |g| from rows with sign-symmetric noise: median z^2 trimmed |z|<10", round(median(zr[abs(zr) < 10]^2) / qchisq(.5, 1), 3))
add("B4k_QQ", "share of rows P<0.05 / P<0.01 / P<1e-4 / P<5.5e-5 (Bonf)", paste(round(100 * mean(p < .05), 1), round(100 * mean(p < .01), 1), round(100 * mean(p < 1e-4), 1), round(100 * mean(p < .05 / 916), 1), sep = " / "), "expected under global null 5 / 1 / 0.01 / 0.005")
## QQ plot code audit: expected quantiles used are raw sorted U(0,1), not -log10
add("B4k_QQ", "Rmd QQ chunk x-axis", "exppvalues <- sort(runif(n)) is plotted against -log10(P) without -log10 transform; xlim 0-10", "BUG: x-axis should be -log10((i-0.5)/n)")
## what the plot would show if done correctly: obs -log10 P vs expected
o <- sort(-log10(p + 1e-17), decreasing = TRUE); e <- -log10((seq_along(o) - .5) / length(o))
add("B4k_QQ", "top-10 observed -log10P vs expected", paste(round(o[1:10], 1), collapse = ","), paste0("expected: ", paste(round(e[1:10], 1), collapse = ",")))
## Does inflation vanish with a random-effects scale? tau^2 via DerSimonian-Laird on g
w <- 1 / pi_$HedgesG.err; g <- pi_$HedgesG; ok2 <- is.finite(w) & is.finite(g)
mu <- sum(w[ok2] * g[ok2]) / sum(w[ok2]); Q <- sum(w[ok2] * (g[ok2] - mu)^2); k <- sum(ok2)
tau2 <- max(0, (Q - (k - 1)) / (sum(w[ok2]) - sum(w[ok2]^2) / sum(w[ok2])))
add("B4k_QQ", "Cochran Q / df, I^2, tau^2 (g, piHe clean)", paste(round(Q / (k - 1), 2), round(100 * max(0, (Q - (k - 1)) / Q), 1), signif(tau2, 3), sep = " / "), "heterogeneity beyond sampling: per-study P < uniform expected even when mean true g=0")
zt <- g[ok2] / sqrt(pi_$HedgesG.err[ok2] + tau2); pt_ <- 2 * pnorm(-abs(zt))
add("B4k_QQ", "Bonferroni hits if testing H0: g_i = mu (true mean) with tau^2 added (prediction-interval style)", sum(pt_ < .05 / 916), "= studies outside the random-effects prediction interval")
add("B4k_QQ", "hits at BH5% same", sum(p.adjust(pt_, "BH") < .05))
## per-study P in |z|: Gaussian vs t on per-locus df
add("B4k_QQ", "median |z| / expected under N(0,1) = 0.674", round(median(abs(z), na.rm = TRUE), 3))
## text claim: "Figure shows inflation assuming t ... making detection anti-conservative" -> t has heavier tails => LESS inflation
add("B4k_QQ", "t(df=2L-2) vs normal: share P<.05 normal / t", paste(round(100 * mean(2 * pnorm(-abs(z)) < .05, na.rm = TRUE), 1), round(100 * mean(2 * pt(-abs(z), pmax(2 * pi_$N.Loci - 2, 1)) < .05, na.rm = TRUE), 1), sep = " / "))
add("B4k_QQ", "pi_$N.Loci median / NA", paste(median(pi_$N.Loci, na.rm = TRUE), sum(is.na(pi_$N.Loci)), sep = " / "))

## ------------------------------------------------------------------ 8. size enrichment bug check
sz <- function(y, lab) { t <- table(as.numeric(pi_$N.Loci > 10), y); f <- fisher.test(t)
  add("B4l_sizeenrich", lab, paste0("OR=", round(f$estimate, 3), " P=", signif(f$p.value, 4)), paste0("table: ", paste(t, collapse = ","))) }
sz(pi_$pvalue_color == -1, "N.Loci>10 vs decline"); sz(pi_$pvalue_color == 1, "N.Loci>10 vs increase")
add("B4l_sizeenrich", "hits by loci>10 (dec/inc): rows with N.Loci>10", paste(sum(pi_$pvalue_color == -1 & pi_$N.Loci > 10, na.rm = TRUE), sum(pi_$pvalue_color == 1 & pi_$N.Loci > 10, na.rm = TRUE), sum(pi_$N.Loci > 10, na.rm = TRUE), sep = " / "),
    "by construction: SE of g ~ sqrt(2/L); more loci -> smaller SE -> more hits; not 'enrichment of decline'")


## ------------------------------------------------------------------ 9. sign test by metric type / sign convention (all 4,023 rows)
d$pc <- (as.numeric(d$Recent.Diversity) - as.numeric(d$Early.Diversity)) / as.numeric(d$Early.Diversity) * 100
disc <- d[ok & is.finite(d$pc) & d$pc != 0, ]
add("B4m_metric", "all non-zero g with defined non-zero %change: n / sign(g)!=sign(%change)", paste(nrow(disc), sum(sign(disc$HedgesG) != sign(disc$pc)), sep = " / "))
dt <- sort(table(disc$Diversity.Type[sign(disc$HedgesG) != sign(disc$pc)]), decreasing = TRUE)
add("B4m_metric", "discordant sign(g) vs sign(%change) by Diversity.Type", paste(names(dt), dt, sep = "=", collapse = ", "))
ddm <- dd %>% group_by(Diversity.Type) %>% summarise(n = n(), pneg = round(100 * mean(neg), 1), P = signif(binom.test(sum(neg), n())$p.value, 3), .groups = "drop") %>% arrange(desc(n))
for (i in 1:min(10, nrow(ddm))) add("B4m_metric", paste0("sign test g<0, ", ddm$Diversity.Type[i]), paste0(ddm$n[i], " rows, ", ddm$pneg[i], "% negative"), paste0("P=", ddm$P[i]))
divtypes <- c("He", "Ho", "pi", "AR", "A", "h", "H", "PIC", "TA", "R", "Ai", "pA", "NPD")
sub1 <- dd[dd$Diversity.Type %in% divtypes, ]
add("B4m_metric", "diversity-type metrics only (He,Ho,pi,AR,A,h,H,PIC,TA,R,Ai,pA,NPD)", paste0(nrow(sub1), " rows, ", round(100 * mean(sub1$neg), 1), "% negative"), paste0("row P=", signif(binom.test(sum(sub1$neg), nrow(sub1))$p.value, 3), "; paper-flip P=", signif(perm_paper(sub1, 10000)["p"], 3)))
sub2 <- dd[!(dd$Diversity.Type %in% divtypes), ]
add("B4m_metric", "other metrics (Ne,Nb,F,Fis,Fst,Freq,Other...)", paste0(nrow(sub2), " rows, ", round(100 * mean(sub2$neg), 1), "% negative"), paste0("row P=", signif(binom.test(sum(sub2$neg), nrow(sub2))$p.value, 3)))
sub3 <- dd[dd$Diversity.Type %in% c("He", "pi", "AR", "A") , ]
add("B4m_metric", "clean-type metrics He,pi,AR,A (all rows, no other filters)", paste0(nrow(sub3), " rows, ", round(100 * mean(sub3$neg), 1), "% negative"), paste0("row P=", signif(binom.test(sum(sub3$neg), nrow(sub3))$p.value, 3)))
## significant rows in all data: direction by g vs by %change
add("B4m_metric", "all-data Bonferroni hits: dec/inc by g (206 rows) vs by %change (rows with %change defined)", paste(paste(sum(sigA & d$HedgesG < 0), sum(sigA & d$HedgesG > 0), sep = "/"), paste(sum(sigA & d$pc < 0, na.rm = TRUE), sum(sigA & d$pc > 0, na.rm = TRUE), sep = "/"), sep = " vs "))
hd <- table(d$Diversity.Type[sigA & is.finite(d$pc) & sign(d$pc) != sign(d$HedgesG)]); add("B4m_metric", "hits with sign(g)!=sign(%change) by metric", paste(names(hd), hd, sep = "=", collapse = ", "))

## ------------------------------------------------------------------ 10. stable-null expectation for the sign fraction (design-matched SMM sims)
sf <- list.files("nullgeneticloss/tmp", pattern = "^micro_(sweep|stable)_Ne[0-9]+(_reps60)?[.]csv$", full.names = TRUE)
res_sim <- NULL
for (f in sf) { x <- read.csv(f, stringsAsFactors = FALSE); x <- x[x$change_c == 0 & is.finite(x$pct_change_sim), c("RowID", "Ne_anc", "rep", "pct_change_sim")]; x$src <- basename(f); res_sim <- rbind(res_sim, x) }
res_sim$RowID <- as.character(res_sim$RowID)
rid <- as.character(d$RowID[match(pi_$observation, d$observation)])
sm_ <- res_sim[res_sim$RowID %in% rid & res_sim$pct_change_sim != 0, ]
agg <- sm_ %>% group_by(Ne_anc, src, rep) %>% summarise(n = n(), pneg = 100 * mean(pct_change_sim < 0), med = median(pct_change_sim), .groups = "drop")
add("B4n_nullsign", "stable-null replicates (Ne x file x rep): n; pct negative range (all clean rows with sim)", paste0(nrow(agg), "; ", round(min(agg$pneg), 1), "-", round(max(agg$pneg), 1)), paste0("mean ", round(mean(agg$pneg), 2), "; observed clean pi/He 57.9"))
by_ne <- agg %>% group_by(Ne_anc) %>% summarise(m = round(mean(pneg), 2), lo = round(min(pneg), 1), hi = round(max(pneg), 1), .groups = "drop")
for (i in seq_len(nrow(by_ne))) add("B4n_nullsign", paste0("Ne ", by_ne$Ne_anc[i], " pct negative stable null mean [min,max]"), paste0(by_ne$m[i], " [", by_ne$lo[i], ", ", by_ne$hi[i], "]"))
add("B4n_nullsign", "share of stable replicates with pct negative >= 57.9", round(mean(agg$pneg >= 57.9), 4))
## by generation stratum for <=1 and >10 (rows map)
gi <- pi_$Gen.interval[match(rid, rid)]; names(gi) <- rid
sm_$gen <- gi[sm_$RowID]
for (nm in c("<=1", ">10")) { z <- if (nm == "<=1") sm_[sm_$gen <= 1, ] else sm_[sm_$gen > 10, ]
  a2 <- z %>% group_by(Ne_anc, src, rep) %>% summarise(pneg = 100 * mean(pct_change_sim < 0), .groups = "drop")
  add("B4n_nullsign", paste0("stable null pct negative, gen ", nm), paste0(round(mean(a2$pneg), 1), " [", round(min(a2$pneg), 1), ", ", round(max(a2$pneg), 1), "]"), "observed He rows analogue in strata table") }
## observed sign fraction on exactly the simulated He rows
obs_rows <- pi_[rid %in% unique(res_sim$RowID) & pi_$Percent.Change != 0, ]
add("B4n_nullsign", "observed pct negative on the rows that have a null", paste0(round(100 * mean(obs_rows$Percent.Change < 0), 1), "% of ", nrow(obs_rows)))

## ------------------------------------------------------------------ 11. extra: all-data cross-paper species concordance (diversity types) and >10 gen tail clustering
dv <- d[d$Diversity.Type %in% c("He", "pi", "AR", "A") & !is.na(d$HedgesG) & d$HedgesG != 0, ]
dv$Percent.Change <- ifelse(is.finite(dv$HedgesG), dv$HedgesG, NA)  # sign carrier = g
cs2 <- cross(dv %>% mutate(Percent.Change = HedgesG), 500)
add("B4j_S3", "species concordance CROSS-PAPER pairs, all rows of He/pi/AR/A (sign of g)", paste(names(cs2), cs2, sep = "=", collapse = "; "))
z10 <- xx[xx$Gen.interval > 10, ]
add("B4h_beyond_null", "gen >10: below/above (He)", paste0(sum(z10$lo), "/", sum(z10$hi), " of ", nrow(z10), " = ", round(100 * mean(z10$lo), 1), "% vs ", round(100 * mean(z10$hi), 1), "%"), paste0("row binom P=", signif(binom.test(sum(z10$lo), sum(z10$lo) + sum(z10$hi))$p.value, 3), "; paper-flip P=", signif(pf(z10), 3), "; papers=", length(unique(z10$PaperID))))


## ------------------------------------------------------------------ 12. kakapo under BH; observed clean pi/He strata sign fractions (to compare with the stable-null strata)
zz <- pi_$HedgesG / sqrt(pi_$HedgesG.err); pp_ <- 2 * pnorm(-abs(zz)); qq_ <- p.adjust(pp_, "BH")
ik <- grep("Strigops", pi_$Binomen.rotl)
add("B4h_beyond_null", "kakapo: nominal P / BH q / Holm P (g test)", paste(signif(pp_[ik], 3), signif(qq_[ik], 3), signif(p.adjust(pp_, "holm")[ik], 3), sep = " / "))
pr <- pi_[is.finite(pi_$Percent.Change) & pi_$Percent.Change != 0, ]
for (nm in c("<=1", ">10")) { z <- if (nm == "<=1") pr[pr$Gen.interval <= 1, ] else pr[pr$Gen.interval > 10, ]
  add("B4n_nullsign", paste0("observed clean pi/He pct negative, gen ", nm), paste0(round(100 * mean(z$Percent.Change < 0), 1), "% of ", nrow(z)), paste0("binom P=", signif(binom.test(sum(z$Percent.Change < 0), nrow(z))$p.value, 3))) }


## ------------------------------------------------------------------ 13. all-data Bonferroni hits restricted to diversity-type metrics (m = 4023 kept)
dvt <- d$Diversity.Type %in% divtypes
add("B4c_all_4023", "hits among diversity-type metrics: n; dec/inc by g", paste0(sum(sigA & dvt), "; ", sum(sigA & dvt & d$HedgesG < 0), "/", sum(sigA & dvt & d$HedgesG > 0)), paste0("binom P=", signif(binom.test(sum(sigA & dvt & d$HedgesG < 0), sum(sigA & dvt))$p.value, 3)))
add("B4c_all_4023", "hits among non-diversity metrics: n; dec/inc by g", paste0(sum(sigA & !dvt), "; ", sum(sigA & !dvt & d$HedgesG < 0), "/", sum(sigA & !dvt & d$HedgesG > 0)))
bt2 <- table(d$Diversity.Type[sigA & !dvt]); add("B4c_all_4023", "non-diversity hits by type", paste(names(bt2), bt2, sep = "=", collapse = ", "))
hp <- d[sigA & dvt, ]; add("B4c_all_4023", "diversity-type hits: n papers / species; paper-level dec-only/inc-only/mixed", paste(length(unique(hp$PaperID)), length(unique(hp$Binomen.rotl)), paste(with(hp %>% group_by(PaperID) %>% summarise(a = sum(HedgesG < 0), b = sum(HedgesG > 0), .groups = "drop"), c(sum(a > 0 & b == 0), sum(b > 0 & a == 0), sum(a > 0 & b > 0))), collapse = "/"), sep = "; "))

res <- do.call(rbind, out)
write.csv(res, "tmp/b4_tests.csv", row.names = FALSE)
cat("\nWrote tmp/b4_tests.csv with", nrow(res), "rows\n")
