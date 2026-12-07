# Regression tests for ESS: failed proposals must shrink the ellipse bracket
# rather than count as acceptance, and a collapsed bracket keeps the current
# point. ESS uses the likelihood-only convention (VarCov is the prior).

test_that(".mcmcess matches a truncated-normal posterior", {
  Data <- list(parm.names = "x", mon.names = "x", N = 1)
  # Likelihood flat on (0,4), errors outside; prior N(0,1) via VarCov
  Model <- function(parm, Data) {
    if (parm[1] <= 0 || parm[1] >= 4) stop("outside support")
    list(LP = 0, Dev = 0, Monitor = 0, parm = parm, yhat = 0)
  }
  set.seed(2417)
  n <- 30000
  out <- getFromNamespace(".mcmcess", "LaplacesDemon")(
    Model = Model, Data = Data, Iterations = n, Status = 1e9, Thinning = 1,
    Specs = list(B = NULL),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, 1, 1), LIV = 1,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(c(0.1), Data),
    ScaleF = 1, thinned = matrix(NA_real_, n + 1, 1),
    VarCov = matrix(1, 1, 1),
    Debug = list(DB.chol = FALSE, DB.eigen = FALSE, DB.Model = FALSE),
    LogFile = ""
  )
  x <- out$thinned[-1, 1]
  mt <- (dnorm(0) - dnorm(4)) / (pnorm(4) - pnorm(0))
  vt <- 1 + (0 * dnorm(0) - 4 * dnorm(4)) / (pnorm(4) - pnorm(0)) - mt^2
  expect_equal(sum(x <= 0 | x >= 4), 0)
  expect_equal(mean(x), mt, tolerance = 0.03)
  expect_equal(var(x), vt, tolerance = 0.03)
})

test_that(".mcmcess recovers a Gaussian posterior under the likelihood convention", {
  Data <- list(parm.names = "x", mon.names = "x", N = 1)
  Model <- function(parm, Data) {
    ll <- dnorm(parm[1], 1, 1, log = TRUE)
    list(LP = ll, Dev = -2 * ll, Monitor = ll, parm = parm, yhat = 0)
  }
  set.seed(2417)
  n <- 20000
  out <- getFromNamespace(".mcmcess", "LaplacesDemon")(
    Model = Model, Data = Data, Iterations = n, Status = 1e9, Thinning = 1,
    Specs = list(B = NULL),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, 1, 1), LIV = 1,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(c(0), Data),
    ScaleF = 1, thinned = matrix(NA_real_, n + 1, 1),
    VarCov = matrix(1, 1, 1),
    Debug = list(DB.chol = FALSE, DB.eigen = FALSE, DB.Model = FALSE),
    LogFile = ""
  )
  x <- out$thinned[-1, 1]
  expect_equal(mean(x), 0.5, tolerance = 0.05)
  expect_equal(var(x), 0.5, tolerance = 0.05)
})