# Verification tests for CHARM: the non-adaptive branch is a symmetric
# hit-and-run componentwise scan; the adaptive branch scales each
# component's step toward alpha.star via a 1/iter Robbins-Monro update.

charm_run <- function(Model, LIV, Specs, init, n, seed) {
  set.seed(seed)
  Data <- list(parm.names = paste0("p", seq_len(LIV)), mon.names = "LP", N = 1)
  getFromNamespace(".mcmccharm", "LaplacesDemon")(
    Model = Model, Data = Data, Iterations = n, Status = 1e9, Thinning = 1,
    Specs = Specs, Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, n + 1, LIV), LIV = LIV,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(init, Data), ScaleF = 1,
    thinned = matrix(NA_real_, n + 1, LIV),
    Debug = list(DB.Model = FALSE), LogFile = ""
  )
}

charm_norm_model <- function(parm, Data) {
  lp <- sum(dnorm(parm, 0, 1, log = TRUE))
  list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
}

test_that(".mcmccharm non-adaptive branch recovers N(0, I) moments", {
  skip_on_cran()
  out <- charm_run(charm_norm_model, 3, list(alpha.star = NA),
                   c(0.5, -0.5, 0.2), 40000, 3181)
  X <- out$thinned[-1, ]
  expect_equal(unname(colMeans(X)), rep(0, 3), tolerance = 0.06)
  expect_equal(unname(apply(X, 2, var)), rep(1, 3), tolerance = 0.08)
})

test_that(".mcmccharm adaptive branch recovers moments and target rate", {
  skip_on_cran()
  out <- charm_run(charm_norm_model, 3, list(alpha.star = 0.44),
                   c(0.5, -0.5, 0.2), 40000, 3181)
  X <- out$thinned[-1, ]
  expect_equal(unname(colMeans(X)), rep(0, 3), tolerance = 0.06)
  expect_equal(unname(apply(X, 2, var)), rep(1, 3), tolerance = 0.08)
  expect_equal(out$Acceptance / 40000, 0.44, tolerance = 0.05)
  # tau grows to compensate the small unit-sphere steps
  expect_true(all(tail(out$DiagCovar, 1) > 1))
})