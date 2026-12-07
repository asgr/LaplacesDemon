# Regression tests for AFSS: failed proposals must shrink the bracket (not
# count as slice acceptance), and stepping-out errors must stop expansion
# rather than retract the endpoint inward past the current point.

test_that(".mcmcafss respects bounded support signaled by model errors", {
  Data <- list(parm.names = c("a", "b"), mon.names = "LP", N = 1)
  Model <- function(parm, Data) {
    if (any(abs(parm) >= 2)) stop("outside support")
    list(LP = 0, Dev = 0, Monitor = 0, parm = parm, yhat = 0)
  }
  set.seed(2417)
  n <- 20000
  out <- getFromNamespace(".mcmcafss", "LaplacesDemon")(
    Model = Model, Data = Data, Iterations = n, Status = 1e9, Thinning = 1,
    Specs = list(A = 0, B = NULL, m = c(100, 100), n = 0, w = c(1, 1)),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, n + 1, 2), LIV = 2,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(c(0, 0), Data),
    ScaleF = 1, thinned = matrix(NA_real_, n + 1, 2), VarCov = diag(2),
    Debug = list(DB.chol = FALSE, DB.eigen = FALSE, DB.Model = FALSE),
    LogFile = ""
  )
  X <- out$thinned[-1, ]
  expect_equal(sum(abs(X) >= 2), 0)
  # U(-2,2) variance is 4/3; the bugs gave ~0.85
  expect_equal(apply(X, 2, var), c(4 / 3, 4 / 3), tolerance = 0.1)
})