## 24_era_tails_e4.R  (E4, 2026-10-25)
## Side checks on the calibrated per-row tail test of 22_calibrated_tails.R (same join, same k).
##  (1) Calibrated-tail shares split by the year of the FIRST sample (Supporting Data 3 column `Early.Sampling.Year`,
##      joined by `observation` = row index; checked equal to Year.Midpoint - Interval/2), "< 1990" vs ">= 1990",
##      each split by generation stratum, with paper-bootstrap P for (share below - share above); plus the share of
##      pre-1990 first samples per generation stratum (<= 1, 1-10, > 10).
##  (2) Paper-bootstrap test of the between-stratum contrast in (share below - share above):
##      (> 1 generation) - (<= 1 generation), (> 10) - (<= 1); k fixed at the <= 1-generation value (primary)
##      and k re-estimated inside each resample (sensitivity); plus era contrasts (pre-1990 - from-1990).
##  (3) Share of negative % change by generation stratum (<= 1, 1-2, 2-5, 5-10, > 10) on the clean pi/He rows
##      (../tmp/dfpici_locise.csv, Percent.Change != 0) with a paper-flip permutation P (all signs of a paper flipped
##      together), beside the all-metric dataset (sign of HedgesG != 0, Supporting Data 3).
## k = 1.4826 x MAD of z in the <= 1-generation stratum, z = (obs - null median) / null SD; calibrated tails:
##   below = obs < q50 + k (q05 - q50);  above = obs > q50 + k (q95 - q50).
## Outputs (new, nullgeneticloss/tmp/): e4_era_tails.csv, e4_stratum_contrast.csv, e4_clean_sign_shares.csv
## Run from nullgeneticloss/ root:  Rscript R/24_era_tails_e4.R
suppressPackageStartupMessages({ library(dplyr) })
t0 <- Sys.time(); set.seed(20261024); B <- 2000; NPERM <- 2000
DATA <- file.path("..", "Supporting Data 3 (systematic review dataset)- Final Dataset.csv")
d <- read.csv(DATA, check.names = TRUE, stringsAsFactors = FALSE); d$observation <- seq_len(nrow(d)); d$RowID <- as.character(d$RowID)
ci <- read.csv(file.path("..", "tmp", "dfpici_locise.csv"), check.names = TRUE, stringsAsFactors = FALSE)
x <- d[ci$observation, ]
stopifnot(all(x$PaperID == ci$PaperID), all(x$Binomen.rotl == ci$Binomen.rotl), all(abs(x$Early.Diversity - ci$Early.Diversity) < 1e-9))
ci$RowID <- x$RowID; ci$Early.Sampling.Year <- as.numeric(x$Early.Sampling.Year)
stopifnot(max(abs(as.numeric(x$Year.Midpoint) - as.numeric(x$Interval) / 2 - ci$Early.Sampling.Year)) < 1e-6)
q <- read.csv("tmp/smm_perrow_null_quantiles.csv", stringsAsFactors = FALSE); q$RowID <- as.character(q$RowID)
m <- ci %>% select(observation, RowID, PaperID, Binomen.rotl, Gen.interval, Early.Sampling.Year, Percent.Change, SE.Percent.Change) %>%
  inner_join(q %>% select(RowID, q05, q50, q95, sd_null), by = "RowID") %>%
  filter(is.finite(Percent.Change), is.finite(Gen.interval), is.finite(sd_null), sd_null > 0)
stopifnot(nrow(m) == 901)
m$z <- (m$Percent.Change - m$q50) / m$sd_null
m$gen3 <- as.character(cut(m$Gen.interval, c(-Inf, 1, 10, Inf), labels = c("le1", "gt1_le10", "gt10")))
m$era <- ifelse(m$Early.Sampling.Year < 1990, "pre1990", "from1990")
rsd <- function(z) 1.4826 * mad(z, constant = 1)
k_hat <- rsd(m$z[m$gen3 == "le1"])
kf <- read.csv("tmp/calibrated_tails_k.csv"); stopifnot(abs(k_hat - kf$value[kf$quantity == "k_hat_robustSD_le1"]) < 1e-9, round(k_hat, 2) == 1.64)
flag_lo <- function(s, k) s$Percent.Change < s$q50 + k * (s$q05 - s$q50)
flag_hi <- function(s, k) s$Percent.Change > s$q50 + k * (s$q95 - s$q50)
m$lo <- flag_lo(m, k_hat); m$hi <- flag_hi(m, k_hat)
cat(sprintf("rows %d, papers %d; k = %.4f (fixed); first sample < 1990: %d rows; reproduction of E2: le1 %.1f/%.1f, gt1 %.1f/%.1f, gt10 %.1f/%.1f\n",
            nrow(m), n_distinct(m$PaperID), k_hat, sum(m$era == "pre1990"),
            100 * mean(m$lo[m$gen3 == "le1"]), 100 * mean(m$hi[m$gen3 == "le1"]), 100 * mean(m$lo[m$Gen.interval > 1]), 100 * mean(m$hi[m$Gen.interval > 1]),
            100 * mean(m$lo[m$gen3 == "gt10"]), 100 * mean(m$hi[m$gen3 == "gt10"])))

## stratum membership as logical masks (functions of a data frame so they can be applied to resamples)
G <- list(all = function(s) rep(TRUE, nrow(s)), le1 = function(s) s$gen3 == "le1", gt1 = function(s) s$Gen.interval > 1,
          gt1_le10 = function(s) s$gen3 == "gt1_le10", gt10 = function(s) s$gen3 == "gt10")
E <- list(any = function(s) rep(TRUE, nrow(s)), pre1990 = function(s) s$era == "pre1990", from1990 = function(s) s$era == "from1990")
cells <- expand.grid(era = names(E), gen = names(G), stringsAsFactors = FALSE)
cells$key <- paste(cells$era, cells$gen, sep = ":")
stat_cells <- function(s, lo, hi) {   # per cell: share below, share above, diff, share pre-1990
  t(sapply(seq_len(nrow(cells)), function(i) { w <- E[[cells$era[i]]](s) & G[[cells$gen[i]]](s)
    c(lo = mean(lo[w]), hi = mean(hi[w]), diff = mean(lo[w]) - mean(hi[w]), pre = mean(s$era[w] == "pre1990")) })) }
obs_st <- stat_cells(m, m$lo, m$hi); rownames(obs_st) <- cells$key
papers <- split(seq_len(nrow(m)), m$PaperID); P <- length(papers)
bt_fix <- array(NA_real_, c(nrow(cells), 4, B)); bt_re <- array(NA_real_, c(nrow(cells), 4, B)); kb_all <- numeric(B)
for (b in seq_len(B)) {
  idx <- unlist(papers[sample.int(P, P, replace = TRUE)], use.names = FALSE); mb <- m[idx, ]
  kb <- rsd(mb$z[mb$gen3 == "le1"]); kb_all[b] <- kb
  bt_fix[, , b] <- stat_cells(mb, mb$lo, mb$hi)
  bt_re[, , b]  <- stat_cells(mb, flag_lo(mb, kb), flag_hi(mb, kb)) }
pboot <- function(v) { v <- v[is.finite(v)]; 2 * min(mean(v <= 0), mean(v >= 0)) }   # two-sided percentile-bootstrap P, as in 22_
ci_q <- function(v, p) quantile(v, p, na.rm = TRUE, names = FALSE)

## ---------------------------------------------------------------- (1) era table
tails_rows <- lapply(seq_len(nrow(cells)), function(i) { s <- m[E[[cells$era[i]]](m) & G[[cells$gen[i]]](m), ]
  dv <- bt_fix[i, 3, ]
  data.frame(section = "calibrated_tails", era = cells$era[i], gen_stratum = cells$gen[i], n_rows = nrow(s), n_papers = n_distinct(s$PaperID),
             n_species = n_distinct(s$Binomen.rotl), median_first_year = median(s$Early.Sampling.Year), median_gen = median(s$Gen.interval),
             n_below = sum(s$lo), n_above = sum(s$hi), pct_below5 = 100 * mean(s$lo), pct_above95 = 100 * mean(s$hi),
             diff_pct_points = 100 * (mean(s$lo) - mean(s$hi)), diff_boot_ci_lo = 100 * ci_q(dv, .025), diff_boot_ci_hi = 100 * ci_q(dv, .975),
             p_boot_diff_kfix = pboot(dv), p_boot_diff_kre = pboot(bt_re[i, 3, ]),
             n_pre1990 = sum(s$era == "pre1990"), pct_pre1990 = 100 * mean(s$era == "pre1990"),
             pct_pre1990_boot_lo = 100 * ci_q(bt_fix[i, 4, ], .025), pct_pre1990_boot_hi = 100 * ci_q(bt_fix[i, 4, ], .975), k = k_hat, B = B) })
era_tab <- bind_rows(tails_rows)
era_tab$section[era_tab$era == "any"] <- "calibrated_tails_and_pre1990_share"
era_tab$pct_pre1990_boot_lo[era_tab$era != "any"] <- NA; era_tab$pct_pre1990_boot_hi[era_tab$era != "any"] <- NA
era_tab <- era_tab %>% mutate(era = factor(era, c("any", "pre1990", "from1990")), gen_stratum = factor(gen_stratum, names(G))) %>% arrange(era, gen_stratum) %>%
  mutate(across(c(era, gen_stratum), as.character))
write.csv(era_tab, "tmp/e4_era_tails.csv", row.names = FALSE)

## ---------------------------------------------------------------- (2) between-stratum contrasts of (below - above)
contr <- list(c("any:gt1", "any:le1"), c("any:gt10", "any:le1"), c("any:gt1_le10", "any:le1"),
              c("pre1990:all", "from1990:all"), c("pre1990:le1", "from1990:le1"), c("pre1990:gt1", "from1990:gt1"),
              c("pre1990:gt10", "from1990:gt10"))
ix <- setNames(seq_len(nrow(cells)), cells$key)
con_tab <- bind_rows(lapply(contr, function(cc) {
  est <- obs_st[cc[1], "diff"] - obs_st[cc[2], "diff"]
  vf <- bt_fix[ix[cc[1]], 3, ] - bt_fix[ix[cc[2]], 3, ]; vr <- bt_re[ix[cc[1]], 3, ] - bt_re[ix[cc[2]], 3, ]
  data.frame(contrast = paste0("(", cc[1], ") - (", cc[2], ")"), type = ifelse(grepl("^any", cc[1]), "generation (pre-specified)", "era (extra)"),
             n_rows_A = sum(E[[sub(":.*", "", cc[1])]](m) & G[[sub(".*:", "", cc[1])]](m)), n_rows_B = sum(E[[sub(":.*", "", cc[2])]](m) & G[[sub(".*:", "", cc[2])]](m)),
             diff_A_pct = 100 * obs_st[cc[1], "diff"], diff_B_pct = 100 * obs_st[cc[2], "diff"],
             estimate_pct_points = 100 * est, boot_ci_lo_kfix = 100 * ci_q(vf, .025), boot_ci_hi_kfix = 100 * ci_q(vf, .975), p_boot_kfix = pboot(vf),
             boot_ci_lo_kre = 100 * ci_q(vr, .025), boot_ci_hi_kre = 100 * ci_q(vr, .975), p_boot_kre = pboot(vr),
             boot_sd_kfix = 100 * sd(vf, na.rm = TRUE), k = k_hat, B = B, n_papers = P) }))
write.csv(con_tab, "tmp/e4_stratum_contrast.csv", row.names = FALSE)

## ---------------------------------------------------------------- (3) sign shares with paper-flip permutation
cut5 <- function(g) as.character(cut(g, c(-Inf, 1, 2, 5, 10, Inf), labels = c("le1", "1-2", "2-5", "5-10", "gt10")))
flipP <- function(neg, paper, nperm) {   # neg: logical (TRUE = negative); all signs of a paper flipped together
  n <- length(neg); tab <- table(factor(paper), neg); np <- tab[, "TRUE"]; pp <- tab[, "FALSE"]
  obs <- sum(np) / n; perm <- vapply(seq_len(nperm), function(i) { f <- runif(length(np)) < 0.5; sum(ifelse(f, pp, np)) / n }, 0)
  c(share = obs, p_flip = (1 + sum(abs(perm - 0.5) >= abs(obs - 0.5) - 1e-12)) / (nperm + 1), n_papers = length(np),
    perm_lo = quantile(perm, .025, names = FALSE), perm_hi = quantile(perm, .975, names = FALSE)) }
sign_block <- function(df, val, label) {
  df <- df[is.finite(df[[val]]) & df[[val]] != 0 & is.finite(df$Gen.interval), ]; df$g5 <- cut5(df$Gen.interval)
  bind_rows(lapply(c("all", "le1", "1-2", "2-5", "5-10", "gt10"), function(st) { s <- if (st == "all") df else df[df$g5 == st, ]
    r <- flipP(s[[val]] < 0, s$PaperID, NPERM)
    data.frame(dataset = label, value = val, gen_stratum = st, n_rows = nrow(s), n_papers = r[["n_papers"]], n_negative = sum(s[[val]] < 0),
               pct_negative = 100 * r[["share"]], binom_p_naive = binom.test(sum(s[[val]] < 0), nrow(s))$p.value, p_paper_flip = r[["p_flip"]],
               flip_null_95_lo = 100 * r[["perm_lo"]], flip_null_95_hi = 100 * r[["perm_hi"]], nperm = NPERM) })) }
ci$Gen.interval <- as.numeric(ci$Gen.interval); d$Gen.interval <- as.numeric(d$Gen.interval); d$HedgesG <- as.numeric(d$HedgesG)
sg <- bind_rows(sign_block(ci, "Percent.Change", "clean pi/He (dfpici_locise.csv)"),
                sign_block(d, "HedgesG", "all metrics (Supporting Data 3)"),
                sign_block(d[!(d$Other.Direction %in% c("negative", "positive")), ], "HedgesG", "all metrics excl. Other.Direction rows"))
write.csv(sg, "tmp/e4_clean_sign_shares.csv", row.names = FALSE)
od <- d[d$Other.Direction %in% c("negative", "positive") & is.finite(d$HedgesG) & d$HedgesG != 0, ]
cat(sprintf("Other.Direction rows with non-zero g: %d (negative %d); sign(g) == sign(Recent - Early) in %d of them\n", nrow(od), sum(od$Other.Direction == "negative"),
            sum(sign(od$HedgesG) == sign(as.numeric(od$Recent.Diversity) - as.numeric(od$Early.Diversity)), na.rm = TRUE)))

options(width = 250)
cat("\n--- (1) era tails ---\n"); print(era_tab %>% transmute(era, gen_stratum, n_rows, n_papers, below = round(pct_below5, 1), above = round(pct_above95, 1),
  diff = round(diff_pct_points, 1), ci = sprintf("[%.1f, %.1f]", diff_boot_ci_lo, diff_boot_ci_hi), P_kfix = signif(p_boot_diff_kfix, 2), P_kre = signif(p_boot_diff_kre, 2),
  pre1990 = sprintf("%d (%.1f%%) [%.1f, %.1f]", n_pre1990, pct_pre1990, pct_pre1990_boot_lo, pct_pre1990_boot_hi), med_year = median_first_year), row.names = FALSE)
cat("\n--- (2) contrasts ---\n"); print(con_tab %>% transmute(contrast, A = round(diff_A_pct, 1), B = round(diff_B_pct, 1), est = round(estimate_pct_points, 1),
  ci_kfix = sprintf("[%.1f, %.1f]", boot_ci_lo_kfix, boot_ci_hi_kfix), P_kfix = signif(p_boot_kfix, 2), ci_kre = sprintf("[%.1f, %.1f]", boot_ci_lo_kre, boot_ci_hi_kre), P_kre = signif(p_boot_kre, 2)), row.names = FALSE)
cat("\n--- (3) sign shares ---\n"); print(sg %>% transmute(dataset, gen_stratum, n_rows, n_papers, neg = round(pct_negative, 1), P_binom = signif(binom_p_naive, 2), P_flip = signif(p_paper_flip, 2),
  null95 = sprintf("[%.1f, %.1f]", flip_null_95_lo, flip_null_95_hi)), row.names = FALSE)
cat(sprintf("\nk bootstrap (re-estimated) 95%% range %.3f-%.3f\nWrote tmp/e4_era_tails.csv, tmp/e4_stratum_contrast.csv, tmp/e4_clean_sign_shares.csv; runtime %.1f s\n",
            quantile(kb_all, .025), quantile(kb_all, .975), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
