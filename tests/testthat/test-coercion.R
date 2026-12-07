# Regression tests: non-finite log-acceptance must reject (log.u < 0 almost
# surely, so coercing to 0 manufactured certain acceptance). Reachable when
# the INITIAL state has LP = -Inf (proposal LPs are guarded, initial is not).

coercion_data <- list(parm.names = "x", mon.names = "x", N = 1)

model_norm <- function(parm, Data) {
  lp <- dnorm(parm[1], 0, 1, log = TRUE)
  list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
}

test_that(".mcmcam rejects from a -Inf initial state", {
  set.seed(11)
  n <- 500
  Mo0 <- list(LP = -Inf, Dev = Inf, Monitor = 0, parm = 0, yhat = 0)
  out <- getFromNamespace(".mcmcam", "LaplacesDemon")(
    Model = model_norm, Data = coercion_data, Iterations = n, Status = 1e9,
    Thinning = 1, Specs = list(Adaptive = 1e9, Periodicity = 1e9),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, 1, 1), LIV = 1,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Mo0, ScaleF = 1,
    thinned = matrix(NA_real_, n + 1, 1), tuning = 1,
    VarCov = matrix(1, 1, 1),
    Debug = list(DB.chol = FALSE, DB.Model = FALSE), LogFile = ""
  )
  expect_equal(out$Acceptance, 0)
})

test_that(".mcmcrwm rejects from a -Inf initial state", {
  set.seed(11)
  n <- 500
  Mo0 <- list(LP = -Inf, Dev = Inf, Monitor = 0, parm = 0, yhat = 0)
  out <- getFromNamespace(".mcmcrwm", "LaplacesDemon")(
    Model = model_norm, Data = coercion_data, Iterations = n, Status = 1e9,
    Thinning = 1, Specs = list(B = NULL),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, 1, 1), LIV = 1,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Mo0, ScaleF = 1,
    thinned = matrix(NA_real_, n + 1, 1), tuning = 1,
    VarCov = matrix(1, 1, 1),
    Debug = list(DB.chol = FALSE, DB.Model = FALSE), LogFile = ""
  )
  expect_equal(out$Acceptance, 0)
})

test_that(".mcmcamm rejects from a -Inf initial state", {
  set.seed(11)
  n <- 500
  Mo0 <- list(LP = -Inf, Dev = Inf, Monitor = 0, parm = 0, yhat = 0)
  out <- getFromNamespace(".mcmcamm", "LaplacesDemon")(
    Model = model_norm, Data = coercion_data, Iterations = n, Status = 1e9,
    Thinning = 1,
    Specs = list(Adaptive = 1e9, B = NULL, n = 0, Periodicity = 1e9, w = 0.05),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, 1, 1), LIV = 1,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Mo0, ScaleF = 1,
    thinned = matrix(NA_real_, n + 1, 1), tuning = 1,
    VarCov = matrix(1, 1, 1),
    Debug = list(DB.chol = FALSE, DB.eigen = FALSE, DB.Model = FALSE),
    LogFile = ""
  )
  expect_equal(out$Acceptance, 0)
})