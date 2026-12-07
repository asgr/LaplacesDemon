# Verification tests for the reflective slice sampler (RSS): reflective
# direction updates after every step (including the last) make the
# unconditional endpoint acceptance valid; moments must match the target.

rss_run <- function(Model, LIV, Specs, init, n, seed) {
  set.seed(seed)
  Data <- list(parm.names = paste0("p", seq_len(LIV)), mon.names = "LP", N = 1)
  getFromNamespace(".mcmcrss", "LaplacesDemon")(
    Model = Model, Data = Data, Iterations = n, Status = 1e9, Thinning = 1,
    Specs = Specs, Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, n + 1, LIV), LIV = LIV,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(init, Data),
    thinned = matrix(NA_real_, n + 1, LIV),
    Debug = list(DB.Model = FALSE), LogFile = ""
  )
}

test_that(".mcmcrss recovers N(0, I2) moments", {
  skip_on_cran()
  Model <- function(parm, Data) {
    lp <- sum(dnorm(parm, 0, 1, log = TRUE))
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  out <- rss_run(Model, 2, list(m = 10, w = 0.5), c(0.3, -0.2), 15000, 733)
  X <- out$thinned[-1, ]
  expect_equal(unname(colMeans(X)), rep(0, 2), tolerance = 0.06)
  expect_equal(unname(apply(X, 2, var)), rep(1, 2), tolerance = 0.08)
  expect_lt(abs(cov(X)[1, 2]), 0.1)
})

test_that(".mcmcrss reflection arithmetic is warning-free", {
  Model <- function(parm, Data) {
    lp <- sum(dnorm(parm, 0, 1, log = TRUE))
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  # the length-1 matrix from t(p) %*% g used to trigger a deprecation
  # warning on every reflection
  expect_no_warning(
    rss_run(Model, 2, list(m = 10, w = 0.5), c(0.3, -0.2), 200, 733)
  )
})