# Regression test for ADMG: the adaptation exponent must not be scaled by the
# eigenvalue (exp(2*s$d*(rate-0.3)) explodes for large variances).

test_that(".mcmcadmg recovers a large-scale correlated Gaussian", {
  Data <- list(parm.names = c("a", "b"), mon.names = "LP", N = 1)
  Sig <- 100 * (crossprod(matrix(c(1.2, 0.3, -0.4, 0.9), 2)) + diag(2))
  Si <- solve(Sig)
  Model <- function(parm, Data) {
    lp <- -0.5 * as.numeric(t(parm) %*% Si %*% parm)
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  set.seed(3637)
  n <- 30000
  out <- getFromNamespace(".mcmcadmg", "LaplacesDemon")(
    Model = Model, Data = Data, Iterations = n, Status = 1e9, Thinning = 1,
    Specs = list(n = 0, Periodicity = 100),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, n + 1, 2), LIV = 2,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(c(0, 0), Data),
    ScaleF = 1, thinned = matrix(NA_real_, n + 1, 2), VarCov = Sig,
    Debug = list(DB.chol = FALSE, DB.Model = FALSE), LogFile = ""
  )
  X <- out$thinned[-1, ]
  expect_equal(apply(X, 2, var), diag(Sig), tolerance = 0.15)
  expect_gt(out$Acceptance / (n * 2), 0.15)
})