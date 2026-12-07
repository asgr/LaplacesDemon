# Regression test for RDMH: the multiplicative Jacobian log|y/x| = -Inf (reverse
# move impossible) must reject, not be clamped to 0 (accept without Jacobian).

test_that(".mcmcrdmh has the correct lognormal stationary distribution", {
  Data <- list(parm.names = "x", mon.names = "x", N = 1)
  Model <- function(parm, Data) {
    lp <- dlnorm(parm[1], 0, 1, log = TRUE)
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  set.seed(8181)
  n <- 20000
  out <- getFromNamespace(".mcmcrdmh", "LaplacesDemon")(
    Model = Model, Data = Data, Iterations = n, Status = 1e9, Thinning = 1,
    Specs = list(),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, 1, 1), LIV = 1,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(c(1), Data), ScaleF = 1,
    thinned = matrix(NA_real_, n + 1, 1),
    Debug = list(DB.Model = FALSE), LogFile = ""
  )
  x <- out$thinned[-1, 1]
  expect_equal(sum(x <= 0), 0)
  expect_equal(mean(x), exp(0.5), tolerance = 0.1)
  expect_equal(var(x), (exp(1) - 1) * exp(1), tolerance = 0.15)
})