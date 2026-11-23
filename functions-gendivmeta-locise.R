## functions-gendivmeta-locise.R  (side task E0, 2026-10-25)
## Loci-based standard-error convention for the percentage-change analyses (audit B2, item 1).
## Source AFTER functions-gendivmeta.R. Defines compute_diversity_change_locise(); nothing else is changed.
##
## WHY. compute_diversity_change() divides a reported SD by sqrt(Early.Sample.N) (individuals). The errors
## in Shaw et al.'s table are ACROSS LOCI: for SD rows ES.Early.SD == Early.Error, and for SE rows
## ES.Early.SD / Early.Error = sqrt(N.Loci) (B2 §0). The SE of a study's mean diversity is therefore
## SD_across_loci / sqrt(L), with L the number of loci (Shaw's ES.Early.N / ES.Recent.N, ~ N.Loci).
##
## RULES (applied per time point t = Early, Recent; L_t = ES.t.N, fallback N.Loci):
##  R1 (primary, B2's recommendation): SE_t = ES.t.SD / sqrt(ES.t.N)  -- Shaw's own SD and per-locus n.
##     This equals Error/sqrt(L) for SD rows, the reported SE for SE rows, and the CI-derived SE for CL rows.
##  R2 (fallback, only where R1 is not finite or <= 0), by Error.Type, from the reported error:
##     SD            -> Error / sqrt(L)
##     SE            -> Error (already the SE of the mean over loci; B2: SE rows are unaffected)
##     95CL/90CL     -> parse "lower;upper"; SE = (upper - lower) / (2 * z), z = qnorm(0.975) = 1.96 (95%),
##                      qnorm(0.95) = 1.645 (90%); a single numeric value is treated as the full CI width
##                      (the original's assumption), SE = width / (2 z)
##     95HPD/90HPD/80HPD -> same as CL with the stated level (normal approximation to an HPD interval)
##     Var           -> sqrt(Error / L)  (variance across loci)
##     IQR, p, other -> NA (dropped, as before)
##     Note: the original returned NA for every "lower;upper" string (as.numeric -> NA), silently
##     dropping all CL/HPD rows; R1 and R2 recover them.
##  R3 SD_t (across loci) = SE_t * sqrt(L_t)  (not * sqrt(individuals)).
##  R4 % change SE (independent time points, as before): SE.Percent.Change = 100 * sqrt(SE_e^2 + SE_r^2) / Early.
##     Delta-method SE, log-ratio SE, CIs: same formulas as the original, with the new SE_t.
##     (B5 caveat: same loci at both times means the paired-difference SE is smaller; not modelled here.)
##  R5 Hedges.g.recalc / Hedges.g.SE.recalc use L_t (per-locus n) for J, df, SD.Pooled and the SE,
##     matching Shaw's HedgesG construction (DECISIONS G2; B2 item 7). Hedges.g.SE.recalc is an SE.
##  R6 Effective.N stays the harmonic mean of the INDIVIDUAL sample sizes (unchanged; used as a covariate).
##  Extra returned columns: Early.SE, Recent.SE, SE.source ("ES" = R1, "ErrorType" = R2, NA),
##  SE.Percent.Change.individuals (the old SE, for comparison), L.Early, L.Recent.

parse_interval_se <- function(x, level) {
  x <- as.character(x)
  z <- qnorm(1 - (1 - level) / 2)
  out <- rep(NA_real_, length(x))
  has_semi <- !is.na(x) & grepl(";", x)
  if (any(has_semi)) {
    parts <- strsplit(x[has_semi], ";", fixed = TRUE)
    lo <- suppressWarnings(as.numeric(sapply(parts, `[`, 1)))
    hi <- suppressWarnings(as.numeric(sapply(parts, `[`, 2)))
    out[has_semi] <- abs(hi - lo) / (2 * z)
  }
  single <- !has_semi & !is.na(suppressWarnings(as.numeric(x)))
  out[single] <- suppressWarnings(as.numeric(x[single])) / (2 * z)
  out
}

se_from_error_type <- function(error, L, error_type) {
  et <- as.character(error_type)
  num <- suppressWarnings(as.numeric(as.character(error)))
  lev <- c("95CL" = 0.95, "90CL" = 0.90, "95HPD" = 0.95, "90HPD" = 0.90, "80HPD" = 0.80)
  out <- rep(NA_real_, length(et))
  i <- which(et == "SD");  out[i] <- num[i] / sqrt(L[i])
  i <- which(et == "SE");  out[i] <- num[i]
  i <- which(et == "Var"); out[i] <- sqrt(num[i] / L[i])
  for (k in names(lev)) { i <- which(et == k); if (length(i)) out[i] <- parse_interval_se(error[i], lev[[k]]) }
  out
}

compute_diversity_change_locise <- function(df) {
  num <- function(x) suppressWarnings(as.numeric(as.character(x)))
  n_e <- num(df$Early.Sample.N); n_r <- num(df$Recent.Sample.N)
  L_e <- num(df$ES.Early.N);  L_r <- num(df$ES.Recent.N)
  nl  <- num(df$N.Loci)
  L_e[!is.finite(L_e) | L_e <= 0] <- nl[!is.finite(L_e) | L_e <= 0]
  L_r[!is.finite(L_r) | L_r <= 0] <- nl[!is.finite(L_r) | L_r <= 0]

  # R1
  se_e <- num(df$ES.Early.SD) / sqrt(num(df$ES.Early.N))
  se_r <- num(df$ES.Recent.SD) / sqrt(num(df$ES.Recent.N))
  ok1 <- is.finite(se_e) & se_e > 0 & is.finite(se_r) & se_r > 0
  # R7 (E6, 2026-10-25): for multi-locus marker types with no locus count, Shaw's ES.N sometimes equals the number of
  # individuals (e.g. MHC rows of Ursus thibetanus: SD across loci, ES.N = 53/199). SD/sqrt(individuals) is then not a
  # per-locus SE and understates the error ~5-10x. Treat the SE as undefined for such rows (they stay in unweighted
  # statistics); single-locus sequence markers (nucleotide, haplotype) keep SD/sqrt(individuals), which is their unit.
  first_int <- function(x) suppressWarnings(as.numeric(sub("^[^0-9]*([0-9]+).*$", "\\1", as.character(x))))
  ind_e <- first_int(df$Early.Sample.N); ind_r <- first_int(df$Recent.Sample.N)
  single_locus <- as.character(df$Marker.Type) %in% c("Nucleotide", "Haplotype", "mtDNA", "Sequence")
  undefined_L <- !is.finite(nl) & is.finite(L_e) & is.finite(L_r) & is.finite(ind_e) & is.finite(ind_r) &
                 L_e == ind_e & L_r == ind_r & !single_locus & as.character(df$Error.Type) %in% c("SD", "Var")
  undefined_L[is.na(undefined_L)] <- FALSE
  df$SE.undefined.L <- undefined_L
  # R2
  se_e2 <- se_from_error_type(df$Early.Error, L_e, df$Error.Type)
  se_r2 <- se_from_error_type(df$Recent.Error, L_r, df$Error.Type)
  ok2 <- is.finite(se_e2) & se_e2 > 0 & is.finite(se_r2) & se_r2 > 0
  df$Early.SE  <- ifelse(ok1, se_e, ifelse(ok2, se_e2, NA_real_))
  df$Recent.SE <- ifelse(ok1, se_r, ifelse(ok2, se_r2, NA_real_))
  df$SE.source <- ifelse(ok1, "ES", ifelse(ok2, "ErrorType", NA_character_))
  df$Early.SE[undefined_L] <- NA_real_; df$Recent.SE[undefined_L] <- NA_real_; df$SE.source[undefined_L] <- "undefined (ES.N = individuals, multi-locus marker)"
  df$L.Early <- L_e; df$L.Recent <- L_r

  # old (individuals) SE of % change, for comparison
  old_se <- function(err, n, type) { e <- num(err); ifelse(type == "SD", e / sqrt(n), ifelse(type == "SE", e, ifelse(type == "95CL", (e / 2) / 1.96, NA))) }
  df$SE.Percent.Change.individuals <- 100 * sqrt(old_se(df$Early.Error, n_e, df$Error.Type)^2 +
                                                 old_se(df$Recent.Error, n_r, df$Error.Type)^2) / df$Early.Diversity

  # R3
  df$Early.SD  <- df$Early.SE * sqrt(L_e)
  df$Recent.SD <- df$Recent.SE * sqrt(L_r)
  df$SD.Pooled <- sqrt(((L_e - 1) * df$Early.SD^2 + (L_r - 1) * df$Recent.SD^2) / (L_e + L_r - 2))

  # R6
  df$Effective.N <- 2 * n_e * n_r / (n_e + n_r)

  # R4
  df$Percent.Change <- ((df$Recent.Diversity - df$Early.Diversity) / df$Early.Diversity) * 100
  df$SE.Diff <- sqrt(df$Early.SE^2 + df$Recent.SE^2)
  df$SE.Percent.Change <- (df$SE.Diff / df$Early.Diversity) * 100
  df$SE.Percent.Change.delta <- sqrt((100 / df$Early.Diversity)^2 * df$Recent.SE^2 +
                                     (100 * df$Recent.Diversity / df$Early.Diversity^2)^2 * df$Early.SE^2)
  df$Lower.CI <- df$Percent.Change - 1.96 * df$SE.Percent.Change
  df$Upper.CI <- df$Percent.Change + 1.96 * df$SE.Percent.Change
  df$SD.Percent.Change <- (df$SD.Pooled / df$Early.Diversity) * 100
  df$CV.Percent.Change <- 100 * df$SD.Percent.Change / abs(df$Percent.Change)

  # R5
  dfree <- L_e + L_r - 2
  J <- 1 - (3 / (4 * dfree - 1))
  df$Hedges.g.recalc <- J * (df$Recent.Diversity - df$Early.Diversity) / df$SD.Pooled
  df$Hedges.g.SE.recalc <- sqrt((L_e + L_r) / (L_e * L_r) + df$Hedges.g.recalc^2 / (2 * (L_e + L_r)))  # Shaw's HedgesG.err convention: g^2 / (2 (n1 + n2)); matches 99.4% of rows at 1e-6
  df$Hedges.g.CI.lower.recalc <- df$Hedges.g.recalc - 1.96 * df$Hedges.g.SE.recalc
  df$Hedges.g.CI.upper.recalc <- df$Hedges.g.recalc + 1.96 * df$Hedges.g.SE.recalc

  df$Log.Change <- log(df$Recent.Diversity / df$Early.Diversity)
  df$SE.Log.Change <- sqrt((df$Recent.SE / df$Recent.Diversity)^2 + (df$Early.SE / df$Early.Diversity)^2)
  df$Log.CI.lower <- df$Log.Change - 1.96 * df$SE.Log.Change
  df$Log.CI.upper <- df$Log.Change + 1.96 * df$SE.Log.Change

  df[, c("Recent.Diversity", "Early.Diversity", "Percent.Change",
         "Lower.CI", "Upper.CI", "SE.Percent.Change", "SE.Percent.Change.delta", "SE.Diff",
         "Log.Change", "SE.Log.Change", "Effective.N",
         "Hedges.g.recalc", "Hedges.g.SE.recalc", "Hedges.g.CI.lower.recalc", "Hedges.g.CI.upper.recalc",
         "SD.Percent.Change", "CV.Percent.Change",
         "Early.SE", "Recent.SE", "SE.source", "SE.undefined.L", "L.Early", "L.Recent", "SE.Percent.Change.individuals")]
}
