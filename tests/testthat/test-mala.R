# Regression test for the MALA Hastings ratio: the gradient-drift proposal
# is asymmetric, so LP-only acceptance biases the stationary distribution.

test_that(".mcmcmala has the correct N(0,1) stationary distribution", {
  Data <- list(parm.names = "x", mon.names = "x", N = 1)
  Model <- function(parm, Data) {
    lp <- dnorm(parm[1], 0, 1, log = TRUE)
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  set.seed(6113)
  n <- 30000
  out <- getFromNamespace(".mcmcmala", "LaplacesDemon")(
    Model = Model, Data = Data, Iterations = n, Status = 1e9, Thinning = 1,
    Specs = list(A = 1e6, alpha.star = 0.574, delta = 1e6, gamma = 0.05,
                 epsilon = c(1e-6, 1e-6)),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, 1, 1), LIV = 1,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(c(0), Data), ScaleF = 1,
    thinned = matrix(NA_real_, n + 1, 1), VarCov = matrix(1, 1, 1),
    Debug = list(DB.chol = FALSE, DB.Model = FALSE), LogFile = ""
  )
  x <- out$thinned[-1, 1]
  expect_equal(mean(x), 0, tolerance = 0.1)
  expect_equal(var(x), 1, tolerance = 0.1)
  expect_gt(out$Acceptance / n, 0.3)
})