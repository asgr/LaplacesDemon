# Regression tests for the t-walk: the traverse move must compare the proposal
# to parm (not LP), and blow/hop reverse-kernel densities must use the reverse
# scale computed from the moved pair.

twalk_data <- list(parm.names = "x", mon.names = "x", N = 1)

test_that(".mcmctwalk has the correct N(0,1) stationary distribution", {
  Model <- function(parm, Data) {
    lp <- dnorm(parm[1], 0, 1, log = TRUE)
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  set.seed(8801)
  n <- 60000
  out <- getFromNamespace(".mcmctwalk", "LaplacesDemon")(
    Model = Model, Data = twalk_data, Iterations = n, Status = 1e9,
    Thinning = 1, Specs = list(SIV = 1, n1 = 1, at = 6, aw = 1.5),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, 1, 1), LIV = 1,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(c(0), twalk_data),
    ScaleF = 1, thinned = matrix(NA_real_, n + 1, 1),
    Debug = list(DB.chol = FALSE, DB.Model = FALSE), LogFile = ""
  )
  x <- out$thinned[-1, 1]
  expect_equal(mean(x), 0, tolerance = 0.1)
  expect_equal(var(x), 1, tolerance = 0.08)
})