# Verification tests for pCN: the proposal z'U ~ N(0, VarCov) preserves
# the N(0, VarCov) prior, so the LP-only acceptance ratio is valid ONLY
# when Model returns the likelihood (prior implicit in VarCov). This test
# pins down that convention with a non-diagonal prior.

test_that(".mcmcpcn recovers the conjugate posterior under its prior convention", {
  skip_on_cran()
  Data <- list(parm.names = c("p1", "p2"), mon.names = "LP", N = 1)
  Sig <- matrix(c(1, 0.5, 0.5, 2), 2, 2)
  y <- c(1, -1)
  like_prec <- diag(4, 2)  # observation sd 0.5
  post_cov <- solve(solve(Sig) + like_prec)
  post_mean <- as.vector(post_cov %*% (like_prec %*% y))
  # likelihood only: the N(0, Sig) prior is implicit in VarCov
  Model <- function(parm, Data) {
    ll <- sum(dnorm(y, parm, 0.5, log = TRUE))
    list(LP = ll, Dev = -2 * ll, Monitor = ll, parm = parm, yhat = parm)
  }
  set.seed(2647)
  n <- 60000
  out <- getFromNamespace(".mcmcpcn", "LaplacesDemon")(
    Model = Model, Data = Data, Iterations = n, Status = 1e9, Thinning = 1,
    Specs = list(beta = 0.5), Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, n + 1, 2), LIV = 2,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(c(0, 0), Data), ScaleF = 1,
    thinned = matrix(NA_real_, n + 1, 2), VarCov = Sig,
    Debug = list(DB.Model = FALSE), LogFile = ""
  )
  X <- out$thinned[-1, ]
  expect_equal(unname(colMeans(X)), post_mean, tolerance = 0.06)
  expect_lt(max(abs(cov(X) - post_cov)), 0.03)
})