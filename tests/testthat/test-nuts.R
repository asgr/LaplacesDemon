# Regression test for NUTS: momentum must be N(0, I) to match the kinetic
# term 0.5*||r||^2 used in the slice and acceptance calculations.

test_that(".mcmcnuts has the correct N(0,1) stationary distribution", {
  Data <- list(parm.names = "x", mon.names = "x", N = 1)
  Model <- function(parm, Data) {
    lp <- dnorm(parm[1], 0, 1, log = TRUE)
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  set.seed(3313)
  n <- 12000
  out <- getFromNamespace(".mcmcnuts", "LaplacesDemon")(
    Model = Model, Data = Data, Iterations = n, Status = 1e9, Thinning = 1,
    Specs = list(A = floor(n / 2), delta = 0.8, epsilon = 0.25, Lmax = 10),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, 1, 1), LIV = 1,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(c(0), Data), ScaleF = 1,
    thinned = matrix(NA_real_, n + 1, 1),
    Debug = list(DB.chol = FALSE, DB.Model = FALSE), LogFile = ""
  )
  x <- out$thinned[, 1]
  expect_equal(mean(x), 0, tolerance = 0.1)
  expect_equal(var(x), 1, tolerance = 0.1)
})