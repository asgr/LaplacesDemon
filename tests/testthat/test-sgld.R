# Regression test for SGLD: the update is (eps/2)*grad + N(0, eps), so the
# injected noise sd must be sqrt(eps), not eps.

test_that(".mcmcsgld has approximately the correct stationary spread", {
  f <- tempfile(fileext = ".csv")
  on.exit(unlink(f))
  set.seed(1201)
  y <- rnorm(100, 0, 1)
  write.table(matrix(y, ncol = 1), f, sep = ",", row.names = FALSE,
              col.names = FALSE)
  Data <- list(parm.names = "mu", mon.names = "LP", N = 100, Nr = 100)
  # Self-scaling minibatch likelihood (Nr/size), as SGLD users are expected
  # to provide
  Model <- function(parm, Data) {
    LL <- sum(dnorm(Data$X[, 1], parm[1], 1, log = TRUE)) * (100 / 99)
    LP <- LL + dnorm(parm[1], 0, 10, log = TRUE)
    list(LP = LP, Dev = -2 * LL, Monitor = LP, parm = parm,
         yhat = rep(parm[1], nrow(Data$X)))
  }
  Data0 <- Data
  Data0$X <- matrix(y, ncol = 1)
  set.seed(771)
  n <- 20000
  out <- getFromNamespace(".mcmcsgld", "LaplacesDemon")(
    Model = Model, Data = Data, Iterations = n, Status = 1e9, Thinning = 1,
    Specs = list(epsilon = rep(0.001, n), file = f, Nr = 100, Nc = 1,
                 size = 99),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, 1, 1), LIV = 1,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(c(0), Data0), ScaleF = 1,
    thinned = matrix(NA_real_, n + 1, 1),
    Debug = list(DB.chol = FALSE, DB.Model = FALSE), LogFile = ""
  )
  x <- out$thinned[-1, 1]
  # Posterior sd ~ 1/sqrt(100) = 0.1; the old noise scale gave ~0.003
  expect_equal(sd(x), 0.1, tolerance = 0.25)
  expect_equal(mean(x), sum(y) / 100.01, tolerance = 0.05)
})