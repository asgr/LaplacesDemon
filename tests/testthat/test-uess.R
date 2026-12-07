# Regression tests for the univariate-eigenvector slice sampler:
# shrinkage must test abs(prop.offset) < 1e-100 (the misplaced parenthesis
# terminated shrinkage on ANY negative offset), and the blockwise branch
# must evaluate the full parameter vector.

uess_data <- list(parm.names = "x", mon.names = "x", N = 1)

test_that(".mcmcuess has the correct N(0,1) stationary distribution", {
  Model <- function(parm, Data) {
    lp <- dnorm(parm[1], 0, 1, log = TRUE)
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  set.seed(4001)
  n <- 20000
  out <- getFromNamespace(".mcmcuess", "LaplacesDemon")(
    Model = Model, Data = uess_data, Iterations = n, Status = 1e9,
    Thinning = 1, Specs = list(A = n + 1, B = NULL, m = 0, n = 0),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, n + 1, 1), LIV = 1,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(c(0), uess_data),
    ScaleF = 1, thinned = matrix(NA_real_, n + 1, 1),
    VarCov = matrix(1, 1, 1),
    Debug = list(DB.chol = FALSE, DB.eigen = FALSE, DB.Model = FALSE),
    LogFile = ""
  )
  x <- out$thinned[-1, 1]
  expect_equal(mean(x), 0, tolerance = 0.1)
  expect_equal(var(x), 1, tolerance = 0.1)
})

test_that(".mcmcuess blockwise evaluates the full parameter vector", {
  Data <- list(parm.names = c("a", "b"), mon.names = "LP", N = 1)
  Model <- function(parm, Data) {
    stopifnot(length(parm) == 2)
    lp <- sum(dnorm(parm, 0, 1, log = TRUE))
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  set.seed(4001)
  n <- 5000
  out <- getFromNamespace(".mcmcuess", "LaplacesDemon")(
    Model = Model, Data = Data, Iterations = n, Status = 1e9, Thinning = 1,
    Specs = list(A = n + 1, B = list(1, 2), m = 10, n = 0),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, n + 1, 2), LIV = 2,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(c(0, 0), Data),
    ScaleF = 1, thinned = matrix(NA_real_, n + 1, 2),
    VarCov = list(matrix(1, 1, 1), matrix(1, 1, 1)),
    Debug = list(DB.chol = FALSE, DB.eigen = FALSE, DB.Model = FALSE),
    LogFile = ""
  )
  X <- out$thinned[-1, ]
  expect_equal(colMeans(X), c(0, 0), tolerance = 0.15)
  expect_equal(apply(X, 2, var), c(1, 1), tolerance = 0.15)
})