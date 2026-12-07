# Regression test for Gibbs: a non-finite Model result after a full-conditional
# draw must not propagate into the saved chain (the MWG branch guards this;
# the FC branch did not).

test_that(".mcmcgibbs keeps non-finite states out of the chain", {
  Data <- list(parm.names = "x", mon.names = "x", N = 1)
  FC <- function(parm, Data) rnorm(1, 0, 1)
  Model <- function(parm, Data) {
    lp <- if (abs(parm[1]) > 3) NaN else dnorm(parm[1], log = TRUE)
    list(LP = lp, Dev = 0, Monitor = 0, parm = parm, yhat = 0)
  }
  set.seed(44)
  n <- 2000
  out <- getFromNamespace(".mcmcgibbs", "LaplacesDemon")(
    Model = Model, Data = Data, Iterations = n, Status = 1e9, Thinning = 1,
    Specs = list(FC = FC, MWG = NULL),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, 1, 1), LIV = 1,
    Mon = matrix(NA_real_, n + 1, 1),
    Mo0 = list(LP = 0, Dev = 0, Monitor = 0, parm = 0, yhat = 0),
    ScaleF = 1, thinned = matrix(NA_real_, n + 1, 1), tuning = 1,
    Debug = list(DB.Model = FALSE), LogFile = ""
  )
  x <- out$thinned[-1, 1]
  expect_equal(sum(!is.finite(x)), 0)
  expect_lte(max(abs(x)), 3)
})