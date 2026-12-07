# Regression tests for HMCDA: acceptance must use the log-posterior (not the
# parameter vector), momentum must be N(0, I), and leapfrog must apply each
# interior gradient once with a final half-step.

test_that(".mcmchmcda has the correct N(0,1) stationary distribution", {
  Data <- list(parm.names = "x", mon.names = "x", N = 1)
  Model <- function(parm, Data) {
    lp <- dnorm(parm[1], 0, 1, log = TRUE)
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  set.seed(4419)
  n <- 10000
  out <- getFromNamespace(".mcmchmcda", "LaplacesDemon")(
    Model = Model, Data = Data, Iterations = n, Status = 1e9, Thinning = 1,
    Specs = list(A = floor(n / 2), delta = 0.65, epsilon = 0.1, Lmax = 100,
                 lambda = 1),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, 1, 1), LIV = 1,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(c(0), Data), ScaleF = 1,
    thinned = matrix(NA_real_, n + 1, 1),
    Debug = list(DB.chol = FALSE, DB.Model = FALSE), LogFile = ""
  )
  x <- out$thinned[-1, 1]
  expect_equal(mean(x), 0, tolerance = 0.1)
  expect_equal(var(x), 1, tolerance = 0.15)
  expect_gt(out$Acceptance / n, 0.4)
})