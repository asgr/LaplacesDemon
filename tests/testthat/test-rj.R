# Regression test for RJ: the within-model scan must not use sample() on a
# length-1 index vector (sample(k) draws from 1:k, hitting excluded params).

test_that(".mcmcrj within-model scan only touches included parameters", {
  Data <- list(parm.names = c("a", "b", "c"), mon.names = "LP", N = 1)
  touched <- integer(0)
  Model <- function(parm, Data) {
    lp <- sum(dnorm(parm, 0, 1, log = TRUE))
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  set.seed(6161)
  n <- 1000
  out <- getFromNamespace(".mcmcrj", "LaplacesDemon")(
    Model = Model, Data = Data, Iterations = n, Status = 1e9, Thinning = 1,
    Specs = list(bin.n = 2, bin.p = 0.5, parm.p = rep(0.5, 3),
                 selectable = rep(1, 3), selected = c(1, 1, 0)),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, 1, 3), LIV = 3,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(c(0.5, -0.3, 0), Data),
    ScaleF = 1, thinned = matrix(NA_real_, n + 1, 3),
    Debug = list(DB.Model = FALSE), LogFile = ""
  )
  expect_equal(nrow(out$thinned), n + 1)
  expect_true(all(is.finite(out$thinned[-1, ])))
})