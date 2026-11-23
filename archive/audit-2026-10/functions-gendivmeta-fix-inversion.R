# functions-gendivmeta-fix-inversion.R
# Agent E1, 2026-10-25. Corrected drift inversion for scenario 1b (Text S4).
#
# Bug in functions-gendivmeta.R::G_inv_drift_population_loss (line ~1039):
#   Mx <- -dat$Percent.Change / 100      # percent -> fraction
#   G_estim_drift(): retained <- 1 - X / 100   # divides the fraction by 100 again
# so X entered the formula as a fraction of a fraction and N1 was inflated ~100x
# (exactly 100x for t = 1; ~100x for small X at any t).
#
# Correct inversion (Mathematical Appendix; Table S18):
#   X_pi = 1 - (1 - 1/(2 N1))^t   =>   N1 = 1 / (2 * (1 - (1 - X_pi)^(1/t))),  X_pi a FRACTION.
# Same interface and return columns (Mx, Mxzero, Nx, Pop.Bottleneck, Percent.Change)
# as the original, so it is a drop-in replacement inside wrapper_model().

G_inv_drift_population_loss_fixed <- function(dat, generations = 1) {
  # X is the FRACTION of pi lost (0-1), t the number of generations
  G_estim_drift <- function(X, t) {
    retained <- 1 - X
    N <- 1 / (2 * (1 - retained^(1 / t)))
    return(N)
  }
  ## Convert percent change to fraction lost (declines positive)
  Mx <- -dat$Percent.Change / 100
  # Keep in [0,1]; increases are collapsed to 0 (N1 = Inf), as in the original
  Mxzero <- pmin(pmax(Mx, 0), 1)
  Mxzero[is.na(Mxzero)] <- 0

  myd <- data.frame(Mx = Mx, Mxzero = Mxzero)
  valid_indices <- (1 - Mxzero) >= 0
  myd$Nx <- NA
  myd$Nx[valid_indices] <- G_estim_drift(Mxzero, generations)

  RES <- myd %>%
    mutate(Pop.Bottleneck = myd$Nx,
           Percent.Change = -(Mxzero) * 100)
  return(RES)
}

# Sanity checks (Table S18 / Mathematical Appendix):
#   10% loss over 5 generations  -> N1 ~ 24
#   10% loss over 10 generations -> N1 ~ 48
#   1.4% loss over 10 generations -> N1 ~ 355
if (exists("DEBUG") && isTRUE(DEBUG)) {
  stopifnot(abs(G_inv_drift_population_loss_fixed(data.frame(Percent.Change = -10), 5)$Pop.Bottleneck - 24) < 1)
  stopifnot(abs(G_inv_drift_population_loss_fixed(data.frame(Percent.Change = -10), 10)$Pop.Bottleneck - 48) < 1)
}
