# Regression test for IM: the independence ratio is pi(y)/pi(x) * q(x)/q(y);
# the code had the proposal-density sign reversed (d1 - d0), shrinking the
# stationary variance (0.35 instead of 1 on N(0,1) with q = N(0, 1.1)).

test_that(".mcmcim has the correct N(0,1) stationary distribution", {
  Data <- list(parm.names = "x", mon.names = "x", N = 1)
  Model <- function(parm, Data) {
    lp <- dnorm(parm[1], 0, 1, log = TRUE)
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  set.seed(22)
  n <- 20000
  out <- getFromNamespace(".mcmcim", "LaplacesDemon")(
    Model = Model, Data = Data, Iterations = n, Status = 1e9, Thinning = 1,
    Specs = list(mu = 0),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, 1, 1), LIV = 1,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(c(0), Data), ScaleF = 1,
    thinned = matrix(NA_real_, n + 1, 1), VarCov = matrix(1, 1, 1),
    Debug = list(DB.chol = FALSE, DB.Model = FALSE), LogFile = ""
  )
  x <- out$thinned[-1, 1]
  expect_equal(mean(x), 0, tolerance = 0.05)
  expect_equal(var(x), 1, tolerance = 0.05)
})