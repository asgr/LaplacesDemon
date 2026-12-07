# Regression test for DEMC: the jitter term must be runif(LIV, -0.001, 0.001)
# (raising it to the LIV-th power made it degenerate and, for even LIV,
# strictly positive, breaking proposal symmetry).

test_that(".mcmcdemc has the correct N(0,1) stationary distribution", {
  Data <- list(parm.names = "x", mon.names = "x", N = 1)
  Model <- function(parm, Data) {
    lp <- dnorm(parm[1], 0, 1, log = TRUE)
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  set.seed(7103)
  n <- 20000
  Nc <- 6
  Z <- array(0, dim = c(n + 1, 1, Nc))
  Z[1, , ] <- rnorm(Nc)
  out <- getFromNamespace(".mcmcdemc", "LaplacesDemon")(
    Model = Model, Data = Data, Iterations = n, Status = 1e9, Thinning = 1,
    Specs = list(Nc = Nc, Z = Z, gamma = 2.381204 / sqrt(2), w = 0.1),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, 1, 1), LIV = 1,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(Z[1, , 1], Data),
    ScaleF = 1, thinned = matrix(NA_real_, n + 1, 1),
    Debug = list(DB.chol = FALSE, DB.Model = FALSE), LogFile = ""
  )
  x <- out$thinned[-1, 1]
  expect_equal(mean(x), 0, tolerance = 0.1)
  expect_equal(var(x), 1, tolerance = 0.1)
})