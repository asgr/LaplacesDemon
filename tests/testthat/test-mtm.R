# Regression test for MTM: the selected proposal (Mo2) must be guarded against
# non-finite LP like every other Model call, and bounded support must hold.

test_that(".mcmcmtm respects bounded support with -Inf LP", {
  Data <- list(parm.names = "x", mon.names = "x", N = 1)
  Model <- function(parm, Data) {
    lp <- if (abs(parm[1]) < 1) 0 else -Inf
    list(LP = lp, Dev = 0, Monitor = 0, parm = parm, yhat = 0)
  }
  set.seed(5151)
  n <- 10000
  out <- getFromNamespace(".mcmcmtm", "LaplacesDemon")(
    Model = Model, Data = Data, Iterations = n, Status = 1e9, Thinning = 1,
    Specs = list(K = 4, CPUs = 1, Packages = NULL, Dyn.libs = NULL),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, 1, 1), LIV = 1,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(c(0), Data),
    thinned = matrix(NA_real_, n + 1, 1), tuning = 1,
    Debug = list(DB.chol = FALSE, DB.Model = FALSE), LogFile = ""
  )
  x <- out$thinned[-1, 1]
  expect_equal(sum(abs(x) >= 1), 0)
  expect_equal(var(x), 1 / 3, tolerance = 0.1)
})