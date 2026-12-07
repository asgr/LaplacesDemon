# Regression tests for INCA: failed proposals must not reuse a stale/undefined
# log.alpha in the adaptation buffer, and non-finite acceptance rejects.

inca_data <- list(parm.names = "x", mon.names = "x", N = 1)

test_that(".mcmcinca survives a model error on the first proposal", {
  Model <- function(parm, Data) {
    if (abs(parm[1]) > 0.5) stop("out of region")
    lp <- dnorm(parm[1], 0, 0.3, log = TRUE)
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  set.seed(55)
  n <- 300
  out <- getFromNamespace(".mcmcinca", "LaplacesDemon")(
    Model = Model, Data = inca_data, Iterations = n, Status = 1e9,
    Thinning = 1, Specs = list(Adaptive = 100, Periodicity = 50),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, 6, 1), LIV = 1,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(c(0), inca_data),
    ScaleF = 1, thinned = matrix(NA_real_, n + 1, 1), tuning = 1,
    VarCov = matrix(1, 1, 1),
    Debug = list(DB.chol = FALSE, DB.Model = FALSE), LogFile = ""
  )
  expect_equal(nrow(out$thinned), n + 1)
})

test_that(".mcmcinca has the correct N(0,1) stationary distribution", {
  Model <- function(parm, Data) {
    lp <- dnorm(parm[1], 0, 1, log = TRUE)
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  set.seed(55)
  n <- 10000
  out <- getFromNamespace(".mcmcinca", "LaplacesDemon")(
    Model = Model, Data = inca_data, Iterations = n, Status = 1e9,
    Thinning = 1, Specs = list(Adaptive = 500, Periodicity = 50),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, 200, 1), LIV = 1,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(c(0), inca_data),
    ScaleF = 1, thinned = matrix(NA_real_, n + 1, 1), tuning = 1,
    VarCov = matrix(1, 1, 1),
    Debug = list(DB.chol = FALSE, DB.Model = FALSE), LogFile = ""
  )
  x <- out$thinned[-1, 1]
  expect_equal(mean(x), 0, tolerance = 0.1)
  expect_equal(var(x), 1, tolerance = 0.1)
})