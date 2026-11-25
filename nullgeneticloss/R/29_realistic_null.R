## 29_realistic_null.R  (2026-11-25)
## Is the stable-population null too narrow? The matched simulation contains sampling noise only (finite individuals and loci, the same
## loci scored twice, rows independent). This script compares the observed pooled log-ratio change with nulls that carry more noise:
##  A  paper-level sign-flip null: each paper's log ratios are multiplied by +1 or -1 at random. Keeps the data's own dispersion
##     (sampling + design/scoring + real heterogeneity) and its clustering within papers; assumes only symmetry about zero.
##  B  simulated stable null as is (R/27), and with its noise enlarged to what studies spanning one generation or less show:
##     B1 every simulated log ratio multiplied by k (robust SD of observed / simulated log ratios at <= 1 generation);
##     B2 paper-level and row-level noise added so that the simulated variance components at <= 1 generation equal the observed ones.
##  C  small-study asymmetry (Egger-type regression of the log ratio on its standard error; estimates by precision tercile).
## Estimators: the paper's MCMCglmm model (lnRR ~ 1, random ~PaperID, mev = SE^2, weak prior; nitt 13000) and DerSimonian-Laird.
## Output: tmp/realistic_null.csv.   Run from nullgeneticloss/:  NCORE=8 Rscript R/29_realistic_null.R
suppressPackageStartupMessages({ library(dplyr); library(MCMCglmm); library(parallel); library(lme4) })
t0 <- Sys.time(); NCORE <- as.integer(Sys.getenv("NCORE", "8")); NITT <- 13000; BURN <- 3000; THIN <- 10; set.seed(20261125)
d <- read.csv(file.path("..", "Supporting Data 3 (systematic review dataset)- Final Dataset.csv"), check.names = TRUE, stringsAsFactors = FALSE); d$RowID <- as.character(d$RowID)
ci <- read.csv(file.path("..", "tmp", "dfpici_locise.csv"), check.names = TRUE, stringsAsFactors = FALSE); ci$RowID <- d$RowID[ci$observation]
w <- ci[is.finite(ci$Log.Change) & is.finite(ci$SE.Log.Change) & ci$SE.Log.Change > 0, ]; w$v <- w$SE.Log.Change^2
bt <- function(x) 100 * (exp(x) - 1)
prior <- list(R = list(V = 1, nu = 0.002), G = list(G1 = list(V = 1, nu = 0.002)))
mcfit <- function(y, v, paper, seed) { set.seed(seed); df <- data.frame(y = y, v = v, PaperID = factor(paper))
  mean(MCMCglmm(y ~ 1, random = ~PaperID, mev = df$v, data = df, prior = prior, nitt = NITT, burnin = BURN, thin = THIN, verbose = FALSE)$Sol[, 1]) }
dl <- function(y, v) { wi <- 1 / v; mu0 <- sum(wi * y) / sum(wi); tau2 <- max(0, (sum(wi * (y - mu0)^2) - (length(y) - 1)) / (sum(wi) - sum(wi^2) / sum(wi))); ws <- 1 / (v + tau2); sum(ws * y) / sum(ws) }
out <- list(); add <- function(null, set, est, n, obs, x) { q <- quantile(x, c(.025, .975)); out[[length(out) + 1]] <<- data.frame(null, set, estimator = est, n_null = n, observed_pct = bt(obs),
  null_q025 = bt(q[1]), null_q975 = bt(q[2]), null_sd_pct = 100 * sd(x), p_two_sided = (1 + sum(abs(x) >= abs(obs))) / (1 + length(x)), row.names = NULL) }
sets <- list(all = rep(TRUE, nrow(w)), "<=2 gen" = w$Gen.interval <= 2, ">2 gen" = w$Gen.interval > 2)

## ---- A. paper-level sign-flip null ----
for (s in names(sets)) { z <- w[sets[[s]], ]; pid <- as.integer(factor(z$PaperID)); np <- max(pid); obs_dl <- dl(z$Log.Change, z$v)
  x <- replicate(4000, dl(z$Log.Change * sample(c(-1, 1), np, TRUE)[pid], z$v)); add("A sign-flip by paper", s, "DerSimonian-Laird", 4000, obs_dl, x)
  obs_mc <- mcfit(z$Log.Change, z$v, z$PaperID, 1)
  x <- unlist(mclapply(1:300, function(i) { set.seed(100 + i); mcfit(z$Log.Change * sample(c(-1, 1), np, TRUE)[pid], z$v, z$PaperID, 200 + i) }, mc.cores = NCORE))
  add("A sign-flip by paper", s, "MCMCglmm", 300, obs_mc, x); cat(s, "sign-flip done\n") }

## ---- B. simulated stable null, as is and with enlarged noise ----
rd <- function(f, maxrep = Inf) { x <- read.csv(f, stringsAsFactors = FALSE); x <- x[x$change_c == 0 & x$rep < maxrep, c("RowID", "Ne_anc", "rep", "He_early_sim", "He_recent_sim")]; x$src <- basename(f); x$RowID <- as.character(x$RowID); x }
sim <- rbind(do.call(rbind, lapply(list.files("tmp", pattern = "^micro_sweep_Ne[0-9]+[.]csv$", full.names = TRUE), rd, maxrep = 15)),
             do.call(rbind, lapply(list.files("tmp", pattern = "^micro_stable_Ne[0-9]+_reps60[.]csv$", full.names = TRUE), rd)))
m <- sim %>% filter(is.finite(He_early_sim), is.finite(He_recent_sim), He_early_sim > 1e-9, He_recent_sim > 1e-9) %>%
  inner_join(w[, c("RowID", "PaperID", "v", "Gen.interval", "Log.Change")], by = "RowID") %>% mutate(lnrr = log(He_recent_sim / He_early_sim)) %>% filter(is.finite(lnrr), abs(lnrr) < log(11))
m$cell <- paste(m$src, m$Ne_anc, m$rep); cells <- unique(m$cell)
## calibration on rows spanning <= 1 generation (no demographic change expected)
le1 <- m[m$Gen.interval <= 1, ]; o1 <- w[w$RowID %in% unique(le1$RowID) & w$Gen.interval <= 1, ]
rsd <- function(x) mad(x, constant = 1.4826); k <- rsd(o1$Log.Change) / median(tapply(le1$lnrr, le1$cell, rsd))
vc <- function(y, p) { f <- lmer(y ~ 1 + (1 | p)); v <- as.data.frame(VarCorr(f)); c(paper = v$vcov[1], resid = v$vcov[2]) }
trim <- function(z, y) z[abs(z[[y]]) < 0.5, ]                                   # variance components without the extreme rows
vo <- { z <- trim(o1, "Log.Change"); vc(z$Log.Change, z$PaperID) }
vs <- rowMeans(sapply(sample(cells, 40), function(cc) { z <- trim(le1[le1$cell == cc, ], "lnrr"); vc(z$lnrr, z$PaperID) }))
add_p <- max(0, vo["paper"] - vs["paper"]); add_r <- max(0, vo["resid"] - vs["resid"])
cat(sprintf("<=1 generation, %d rows: robust SD of log ratios observed %.4f, simulated %.4f, k = %.2f\n", nrow(o1), rsd(o1$Log.Change), median(tapply(le1$lnrr, le1$cell, rsd)), k))
cat(sprintf("variance components (|lnRR| < 0.5): observed paper %.5f resid %.5f; simulated paper %.5f resid %.5f; added paper SD %.3f, row SD %.3f\n", vo["paper"], vo["resid"], vs["paper"], vs["resid"], sqrt(add_p), sqrt(add_r)))
variants <- list("B0 simulation as is" = function(z) z$lnrr, "B1 simulation x k" = function(z) k * z$lnrr,
                 "B2 simulation + paper and row noise" = function(z) { pid <- as.integer(factor(z$PaperID)); z$lnrr + rnorm(max(pid), 0, sqrt(add_p))[pid] + rnorm(nrow(z), 0, sqrt(add_r)) })
setsm <- list(all = function(g) g > -1, "<=2 gen" = function(g) g <= 2, ">2 gen" = function(g) g > 2)
for (vn in names(variants)) for (s in names(setsm)) {
  ob <- w[w$RowID %in% unique(m$RowID) & setsm[[s]](w$Gen.interval), ]; obs_mc <- mcfit(ob$Log.Change, ob$v, ob$PaperID, 1); obs_dl <- dl(ob$Log.Change, ob$v)
  r <- mclapply(seq_along(cells), function(i) { set.seed(5000 + i); z <- m[m$cell == cells[i] & setsm[[s]](m$Gen.interval), ]; y <- variants[[vn]](z); c(mc = mcfit(y, z$v, z$PaperID, 7000 + i), dl = dl(y, z$v)) }, mc.cores = NCORE)
  r <- do.call(rbind, r); add(vn, s, "MCMCglmm", nrow(r), obs_mc, r[, "mc"]); add(vn, s, "DerSimonian-Laird", nrow(r), obs_dl, r[, "dl"]); cat(vn, s, "done\n") }

## ---- C. small-study asymmetry ----
eg <- lm(Log.Change ~ SE.Log.Change, data = w, weights = 1 / v); cl <- tapply(residuals(eg) * sqrt(1 / w$v), w$PaperID, length)
X <- model.matrix(eg); u <- X * residuals(eg) * (1 / w$v); bread <- solve(t(X) %*% (X / w$v)); meat <- crossprod(rowsum(u, w$PaperID)); V <- bread %*% meat %*% bread
cat(sprintf("\nEgger-type slope of lnRR on its SE (weighted, paper-clustered): %.3f (SE %.3f), z = %.2f; intercept %.2f%%\n", coef(eg)[2], sqrt(V[2, 2]), coef(eg)[2] / sqrt(V[2, 2]), bt(coef(eg)[1])))
w$prec <- cut(w$SE.Log.Change, quantile(w$SE.Log.Change, 0:3 / 3), include.lowest = TRUE, labels = c("most precise third", "middle third", "least precise third"))
for (g in levels(w$prec)) { z <- w[w$prec == g, ]; cat(sprintf("  %-20s n = %d, DL pooled %.2f%%, median %.2f%%, declines %.0f%%\n", g, nrow(z), bt(dl(z$Log.Change, z$v)), bt(median(z$Log.Change)), 100 * mean(z$Log.Change[z$Log.Change != 0] < 0))) }
res <- do.call(rbind, out); write.csv(res, "tmp/realistic_null.csv", row.names = FALSE)
options(width = 200); res[, 5:9] <- round(res[, 5:9], 3); print(res, row.names = FALSE)
cat(sprintf("Done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
