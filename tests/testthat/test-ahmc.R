# Regression test for AHMC: same drift fix as HMC. Adaptation is disabled
# (large Periodicity) to isolate the integrator from the epsilon heuristic.

test_that(".mcmcahmc recovers the target with non-diagonal mass", {
  Data <- list(parm.names = c("a", "b"), mon.names = "LP", N = 1)
  Sig <- crossprod(matrix(c(1.2, 0.3, -0.4, 0.9), 2)) + diag(2)
  Si <- solve(Sig)
  Model <- function(parm, Data) {
    lp <- -0.5 * as.numeric(t(parm) %*% Si %*% parm)
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  m <- matrix(c(1, 0.8, 0.8, 1), 2)
  set.seed(7171)
  n <- 20000
  out <- getFromNamespace(".mcmcahmc", "LaplacesDemon")(
    Model = Model, Data = Data, Iterations = n, Status = 1e9, Thinning = 1,
    Specs = list(epsilon = c(0.1, 0.1), L = 10, m = m, Periodicity = 1e9),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, 1, 2), LIV = 2,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(c(0, 0), Data),
    ScaleF = 1, thinned = matrix(NA_real_, n + 1, 2),
    Debug = list(DB.chol = FALSE, DB.Model = FALSE), LogFile = ""
  )
  X <- out$thinned[-1, ]
  expect_equal(cov(X), Sig, tolerance = 0.1)
  expect_gt(out$Acceptance / n, 0.8)
})