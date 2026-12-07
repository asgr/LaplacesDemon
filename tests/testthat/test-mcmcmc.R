# Regression tests for parallel tempering: the coolest chain's saved state
# must be re-saved after ANY accepted swap involving it (previously only
# swap[1] == coolest triggered the re-save), and workers must evaluate the
# current proposals.

test_that(".mcmcmcmcmc saves the coolest chain consistently", {
  skip_on_cran()
  Data <- list(parm.names = "x", mon.names = "x", N = 1)
  Model <- function(parm, Data) {
    lp <- dnorm(parm[1], 0, 1, log = TRUE)
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  set.seed(6607)
  n <- 2000
  out <- getFromNamespace(".mcmcmcmcmc", "LaplacesDemon")(
    Model = Model, Data = Data, Iterations = n, Status = 1e9, Thinning = 1,
    Specs = list(lambda = 1, CPUs = 2, Packages = NULL, Dyn.libs = NULL),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, 1, 1), LIV = 1,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(c(0), Data), ScaleF = 1,
    thinned = matrix(NA_real_, n + 1, 1), tuning = 1,
    VarCov = matrix(1, 1, 1),
    Debug = list(DB.chol = FALSE, DB.Model = FALSE), LogFile = ""
  )
  x <- out$thinned[-1, 1]
  expect_equal(out$Dev[-1, 1], -2 * dnorm(x, log = TRUE))
  expect_equal(mean(x), 0, tolerance = 0.15)
  expect_equal(var(x), 1, tolerance = 0.15)
})