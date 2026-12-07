# Regression tests for the affine-invariant ensemble sampler stretch move:
# g(z) ∝ 1/sqrt(z) on [1/beta, beta] (Goodman & Weare 2010).

aies_data <- list(parm.names = "x", mon.names = "x", N = 1)

aies_model <- function(parm, Data) {
  lp <- dnorm(parm[1], 0, 1, log = TRUE)
  list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
}

test_that(".mcmcaies has the correct N(0,1) stationary distribution", {
  set.seed(5321)
  Z <- matrix(rnorm(8), 8, 1)
  n <- 30000
  out <- getFromNamespace(".mcmcaies", "LaplacesDemon")(
    Model = aies_model, Data = aies_data, Iterations = n, Status = 1e9,
    Thinning = 1,
    Specs = list(Nc = 8, Z = Z, beta = 2, CPUs = 1, Packages = NULL,
                 Dyn.libs = NULL),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, 1, 1), LIV = 1,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = aies_model(Z[1, ], aies_data),
    ScaleF = 1, thinned = matrix(NA_real_, n + 1, 1),
    Debug = list(DB.chol = FALSE, DB.Model = FALSE), LogFile = ""
  )
  x <- out$thinned[-1, 1]
  expect_equal(mean(x), 0, tolerance = 0.1)
  expect_equal(var(x), 1, tolerance = 0.1)
})