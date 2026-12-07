# Verification tests for SMWG: componentwise Metropolis with a sequential
# (Dyn) scan order. Each component's proposal is symmetric regardless of
# scan order, so moments must match even a correlated target. The
# sample(Dyn) length-1 trap for a 1x1 Dyn matrix only perturbs the scan
# order (efficiency), not validity.

smwg_run <- function(Model, Data, LIV, Dyn, tuning, init, n, seed) {
  set.seed(seed)
  getFromNamespace(".mcmcsmwg", "LaplacesDemon")(
    Model = Model, Data = Data, Iterations = n, Status = 1e9, Thinning = 1,
    Specs = list(Dyn = Dyn), Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, n + 1, LIV), LIV = LIV,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(init, Data), ScaleF = 1,
    thinned = matrix(NA_real_, n + 1, LIV), tuning = tuning,
    parm.names = Data$parm.names, Debug = list(DB.Model = FALSE), LogFile = ""
  )
}

test_that(".mcmcsmwg recovers a correlated bivariate normal", {
  skip_on_cran()
  Data <- list(parm.names = c("p1", "p2"), mon.names = "LP", N = 1)
  S <- matrix(c(1, 0.8, 0.8, 1), 2, 2)
  Si <- solve(S)
  Model <- function(parm, Data) {
    lp <- -0.5 * as.numeric(t(parm) %*% Si %*% parm)
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  out <- smwg_run(Model, Data, 2, matrix(c("p1", "p2"), ncol = 1),
                  c(1.5, 1.5), c(0.3, -0.2), 60000, 1907)
  X <- out$thinned[-1, ]
  expect_equal(unname(colMeans(X)), rep(0, 2), tolerance = 0.06)
  expect_lt(max(abs(cov(X) - S)), 0.08)
})

test_that(".mcmcsmwg handles a 1x1 Dyn matrix without bias", {
  Data <- list(parm.names = c("p1", "p2", "p3"), mon.names = "LP", N = 1)
  Model <- function(parm, Data) {
    lp <- sum(dnorm(parm, 0, 1, log = TRUE))
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  out <- smwg_run(Model, Data, 3, matrix("p3", 1, 1), rep(1.5, 3),
                  c(0.3, -0.2, 0.5), 20000, 1907)
  X <- out$thinned[-1, ]
  expect_true(all(is.finite(X)))
  expect_equal(unname(colMeans(X)), rep(0, 3), tolerance = 0.06)
  expect_equal(unname(apply(X, 2, var)), rep(1, 3), tolerance = 0.1)
})