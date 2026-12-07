# Regression tests for OHSS: short adaptation windows must not crash on the
# undefined VarCov2, and failed proposals must shrink the hyperrectangle.

ohss_data <- list(parm.names = c("a", "b"), mon.names = "LP", N = 1)

run_ohss <- function(Model, seed, n, A) {
  set.seed(seed)
  Mo0 <- Model(c(0, 0), ohss_data)
  getFromNamespace(".mcmcohss", "LaplacesDemon")(
    Model = Model, Data = ohss_data, Iterations = n, Status = 1e9,
    Thinning = 1, Specs = list(A = A, n = 0),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, n + 1, 2), LIV = 2,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Mo0, ScaleF = 1,
    thinned = matrix(NA_real_, n + 1, 2), VarCov = diag(2),
    Debug = list(DB.chol = FALSE, DB.eigen = FALSE, DB.Model = FALSE),
    LogFile = ""
  )
}

test_that(".mcmcohss completes with A shorter than the decomposition period", {
  Model <- function(parm, Data) {
    lp <- sum(dnorm(parm, 0, 1, log = TRUE))
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  out <- run_ohss(Model, 1717, 500, 5)
  expect_equal(nrow(out$thinned), 501)
})

test_that(".mcmcohss respects error-signaled bounded support", {
  Model <- function(parm, Data) {
    if (any(abs(parm) >= 2)) stop("outside support")
    list(LP = 0, Dev = 0, Monitor = 0, parm = parm, yhat = 0)
  }
  out <- run_ohss(Model, 1717, 20000, 0)
  X <- out$thinned[-1, ]
  expect_equal(sum(abs(X) >= 2), 0)
  expect_equal(apply(X, 2, var), c(4 / 3, 4 / 3), tolerance = 0.1)
})