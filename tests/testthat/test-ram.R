# Regression tests for RAM: the adaptation must factor the UPDATED covariance
# (chol of the old matrix breaks the S -> S(I + eta(...)UU'/|U|^2)S' recursion),
# and failed proposals must not reuse a stale/undefined acceptance probability.

ram_data <- list(parm.names = "x", mon.names = "x", N = 1)

test_that(".mcmcram adapts toward the target acceptance rate", {
  Model <- function(parm, Data) {
    lp <- dnorm(parm[1], 0, 2, log = TRUE)
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  set.seed(1913)
  n <- 30000
  out <- getFromNamespace(".mcmcram", "LaplacesDemon")(
    Model = Model, Data = ram_data, Iterations = n, Status = 1e9,
    Thinning = 1,
    Specs = list(alpha.star = 0.234, B = NULL, Dist = "N", gamma = 0.66,
                 n = 0),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, n + 1, 1), LIV = 1,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(c(0), ram_data),
    ScaleF = 1, thinned = matrix(NA_real_, n + 1, 1),
    VarCov = matrix(1, 1, 1),
    Debug = list(DB.chol = FALSE, DB.Model = FALSE), LogFile = ""
  )
  expect_equal(out$Acceptance / n, 0.234, tolerance = 0.05)
  x <- out$thinned[-1, 1]
  expect_equal(var(x), 4, tolerance = 0.1)
})

test_that(".mcmcram survives a model error on the first proposal", {
  Model <- function(parm, Data) {
    if (abs(parm[1]) > 0.5) stop("out of region")
    lp <- dnorm(parm[1], 0, 0.3, log = TRUE)
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  set.seed(55)
  n <- 200
  out <- getFromNamespace(".mcmcram", "LaplacesDemon")(
    Model = Model, Data = ram_data, Iterations = n, Status = 1e9,
    Thinning = 1,
    Specs = list(alpha.star = 0.234, B = NULL, Dist = "N", gamma = 0.66,
                 n = 0),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, n + 1, 1), LIV = 1,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(c(0), ram_data),
    ScaleF = 1, thinned = matrix(NA_real_, n + 1, 1),
    VarCov = matrix(1, 1, 1),
    Debug = list(DB.chol = FALSE, DB.Model = FALSE), LogFile = ""
  )
  expect_equal(length(out$thinned[, 1]), n + 1)
})