# Regression test for SAMWG adaptation: when ALL acceptance rates are below
# the 0.44 target, tuning must shrink (log.tuning[-integer(0)] is a no-op,
# which froze adaptation exactly when it was most needed).

test_that(".mcmcsamwg shrinks tuning when all rates are low", {
  Data <- list(parm.names = c("a", "b"), mon.names = "LP", N = 1)
  Model <- function(parm, Data) {
    lp <- sum(dnorm(parm, 0, 1, log = TRUE))
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  set.seed(5051)
  n <- 10000
  out <- getFromNamespace(".mcmcsamwg", "LaplacesDemon")(
    Model = Model, Data = Data, Iterations = n, Status = 1e9, Thinning = 1,
    Specs = list(Dyn = matrix("b", 1, 1), Periodicity = 50),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, floor(n / 50), 2), LIV = 2,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(c(0, 0), Data),
    ScaleF = 1, thinned = matrix(NA_real_, n + 1, 2),
    tuning = c(100, 100), parm.names = Data$parm.names,
    Debug = list(DB.Model = FALSE), LogFile = ""
  )
  # Initial rates are ~0 for both params; tuning must decrease substantially
  expect_lt(out$DiagCovar[nrow(out$DiagCovar), 1], 50)
  expect_lt(out$DiagCovar[nrow(out$DiagCovar), 2], 50)
})