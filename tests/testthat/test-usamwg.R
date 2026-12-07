# Regression tests for USAMWG: Begin=1 must not drop the first dynamic row
# (1:(Begin-1) is c(1,0)), and saved Dev/Mon must correspond to the saved
# parameter row including the current static parameters.

test_that(".mcmcusamwg keeps all rows at Begin=1 and saves consistently", {
  Data <- list(parm.names = c("a", "b"), mon.names = "LP", N = 1)
  Model <- function(parm, Data) {
    lp <- sum(dnorm(parm, 0, 1, log = TRUE))
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  set.seed(31)
  Fit <- list(Posterior1 = matrix(rnorm(200), 100, 2))
  n <- 500
  out <- getFromNamespace(".mcmcusamwg", "LaplacesDemon")(
    Model = Model, Data = Data, Iterations = n, Status = 1e9, Thinning = 1,
    Specs = list(Dyn = matrix("b", 1, 1), Periodicity = 50, Fit = Fit,
                 Begin = 1),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, floor(n / 50), 2), LIV = 2,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(c(0, 0), Data),
    ScaleF = 1, thinned = matrix(NA_real_, n + 1, 2),
    tuning = c(1, 1), parm.names = Data$parm.names,
    Debug = list(DB.Model = FALSE), LogFile = ""
  )
  X <- out$thinned[-1, ]
  expect_equal(nrow(X), n)
  expect_equal(out$Dev[-1, 1], -2 * rowSums(dnorm(X, log = TRUE)))
})