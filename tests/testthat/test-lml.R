# The marginal likelihood is Z = integral L(theta) pi(theta) dtheta, so the
# prior belongs in the estimand. GD and NSIS build importance weights from
# the target density; these tests check that LP enters those weights, and
# that omitting it drops the prior probability of the posterior region.
#
# Truth is analytic: with likelihood N(mu, P^-1) and prior N(0, S), the
# posterior is N(mup, Sp) and log Z has a closed form. Posterior draws are
# taken directly from the exact posterior, so there is no MCMC error.

analytic_case <- function(d = 2, sdp = 2.5, seed = 1234, n = 2e5) {
  A <- diag(rep(1, d))
  if (d > 1) A[lower.tri(A)] <- 0.8
  P <- solve(A %*% t(A) + diag(1e-2, d))
  mu <- seq(0.6, -0.3, length.out = d)
  S <- diag(sdp^2, d)
  Q <- P + solve(S)
  Sp <- solve(Q)
  mup <- as.numeric(Sp %*% (P %*% mu))
  logZ <- -0.5 * as.numeric(determinant(S)$modulus) -
    0.5 * as.numeric(determinant(Q)$modulus) -
    0.5 * as.numeric(t(mu) %*% P %*% mu) +
    0.5 * as.numeric(t(P %*% mu) %*% Sp %*% (P %*% mu))
  set.seed(seed)
  theta <- mup + matrix(rnorm(n * d), n, d) %*% chol(Sp)
  LL <- apply(theta, 1, function(z) {
    u <- z - mu
    -0.5 * sum(u * (P %*% u))
  })
  LP <- apply(theta, 1, function(z) {
    -0.5 * sum(z * solve(S, z)) -
      0.5 * as.numeric(determinant(S)$modulus) - 0.5 * d * log(2 * pi)
  })
  list(theta = theta, LL = LL, LP = LP, logZ = logZ, Modes = mup, Covar = Sp,
       mu = mu, P = P, S = S, Sp = Sp)
}

test_that("GD with LP recovers the analytic log marginal likelihood", {
  cs <- analytic_case()
  out <- LML(Modes = cs$Modes, theta = cs$theta, LL = cs$LL, LP = cs$LP,
             Covar = cs$Covar, method = "GD")
  expect_equal(out$LML, cs$logZ, tolerance = 1e-6)
})

test_that("GD without LP omits the prior probability of the posterior", {
  cs <- analytic_case()
  with_lp <- LML(Modes = cs$Modes, theta = cs$theta, LL = cs$LL,
                 LP = cs$LP, Covar = cs$Covar, method = "GD")$LML
  expect_output(
    no_lp <- LML(Modes = cs$Modes, theta = cs$theta, LL = cs$LL,
                 Covar = cs$Covar, method = "GD")$LML,
    "LP was not supplied"
  )
  # The omitted term is -log integral g(theta) pi(theta) dtheta over the
  # prior, i.e. the prior density of the posterior region.
  prior_term <- -dmvn(matrix(0, 1, ncol(cs$theta)), cs$Modes,
                      cs$Sp + cs$S, log = TRUE)[1]
  # Monte Carlo error in the two estimates at n = 2e5 is O(0.01), so compare
  # the offset with a tolerance well inside the ~3.8 size of the effect.
  expect_equal(no_lp - with_lp, prior_term, tolerance = 0.05)
  expect_gt(abs(no_lp - cs$logZ), 1)
})

test_that("GD is invariant to a constant shift of LP", {
  cs <- analytic_case(n = 1e5)
  base <- LML(Modes = cs$Modes, theta = cs$theta, LL = cs$LL,
              LP = rep(0, nrow(cs$theta)), Covar = cs$Covar,
              method = "GD")$LML
  for (k in c(-5, 3)) {
    shifted <- LML(Modes = cs$Modes, theta = cs$theta, LL = cs$LL,
                   LP = rep(k, nrow(cs$theta)), Covar = cs$Covar,
                   method = "GD")$LML
    expect_equal(shifted - base, k, tolerance = 1e-8)
  }
})

test_that("NSIS is invariant to a constant shift of LP", {
  cs <- analytic_case(n = 1e5)
  base <- LML(theta = cs$theta, LL = cs$LL, LP = rep(0, nrow(cs$theta)),
              method = "NSIS")$LML
  shifted <- LML(theta = cs$theta, LL = cs$LL,
                 LP = rep(7, nrow(cs$theta)), method = "NSIS")$LML
  expect_equal(shifted - base, 7, tolerance = 1e-6)
})

test_that("NSIS treats LL + LP as the target density", {
  cs <- analytic_case(n = 1e5)
  combined <- LML(theta = cs$theta, LL = cs$LL + cs$LP,
                  LP = rep(0, nrow(cs$theta)), method = "NSIS")$LML
  split <- LML(theta = cs$theta, LL = cs$LL, LP = cs$LP, method = "NSIS")$LML
  expect_equal(combined, split, tolerance = 1e-10)
})

test_that("NSIS is essentially unbiased on a normalised target", {
  # With LL the exact normalised log density and LP = 0, Z = 1 and log Z = 0.
  set.seed(99)
  n <- 3e5
  Sig <- matrix(c(1, 0.5, 0.5, 2), 2, 2)
  theta <- matrix(rnorm(n * 2), n, 2) %*% chol(Sig)
  LL <- dmvn(theta, c(0, 0), Sig, log = TRUE)
  out <- LML(theta = theta, LL = LL, LP = rep(0, n), method = "NSIS")$LML
  expect_lt(abs(out), 0.05)
})

test_that("LP must match the number of rows in theta", {
  cs <- analytic_case(n = 1000)
  expect_error(
    LML(Modes = cs$Modes, theta = cs$theta, LL = cs$LL,
        LP = cs$LP[-1], Covar = cs$Covar, method = "GD"),
    "length of LP"
  )
  expect_error(
    LML(theta = cs$theta, LL = cs$LL, LP = cs$LP[-1], method = "NSIS"),
    "length of LP"
  )
})

test_that("NSIS rejects non-finite LP", {
  cs <- analytic_case(n = 1000)
  LP <- cs$LP
  LP[1] <- -Inf
  expect_error(
    LML(theta = cs$theta, LL = cs$LL, LP = LP, method = "NSIS"),
    "non-finite"
  )
})

test_that("HME does not use LP and is unaffected by it", {
  cs <- analytic_case(n = 1e5)
  a <- LML(LL = cs$LL, method = "HME")$LML
  b <- LML(LL = cs$LL, LP = cs$LP, method = "HME")$LML
  expect_identical(a, b)
})

test_that("LME obtains the prior through LP in Model, not the LP argument", {
  cs <- analytic_case()
  Model <- function(parm, Data) {
    z <- parm - Data$mu
    LL <- -0.5 * sum(z * (Data$P %*% z))
    list(LP = LL - 0.5 * sum(parm^2) / Data$sdp^2, Dev = -2 * LL,
         Monitor = LL, yhat = 0, parm = parm)
  }
  Data <- list(mu = cs$mu, P = cs$P, sdp = 2.5, N = ncol(cs$theta))
  # The Gaussian kernel above is unnormalised, so LME returns log Z plus the
  # missing normalising constant. Check the offset is exactly that constant.
  lognorm <- -0.5 * ncol(cs$theta) * log(2 * pi) -
    0.5 * as.numeric(determinant(cs$S)$modulus)
  out <- LML(Model = Model, Data = Data, Modes = cs$Modes, Covar = cs$Covar,
             method = "LME")
  expect_equal(out$LML, cs$logZ - lognorm, tolerance = 1e-6)
})
test_that("LogPrior recovers log(prior) from Monitor and Deviance", {
  d <- 2
  mu <- c(0.6, -0.3)
  sdp <- 2.5
  Model <- function(parm, Data) {
    LL <- -0.5 * sum((parm - Data$mu)^2)
    logprior <- sum(dnorm(parm, 0, Data$sdp, log = TRUE))
    LP <- LL + logprior
    list(LP = LP, Dev = -2 * LL, Monitor = c(LP = LP), yhat = 0,
         parm = parm)
  }
  Data <- list(mu = mu, sdp = sdp, mon.names = "LP",
               parm.names = c("a", "b"), N = d)
  set.seed(4)
  theta <- matrix(rnorm(2000), 1000, 2)
  LPv <- Devv <- numeric(nrow(theta))
  for (i in seq_len(nrow(theta))) {
    Mo <- Model(theta[i, ], Data)
    LPv[i] <- Mo$LP
    Devv[i] <- Mo$Dev
  }
  got <- LogPrior(cbind(LP = LPv), Data, Devv)
  want <- apply(theta, 1, function(z)
    sum(dnorm(z, 0, sdp, log = TRUE)))
  expect_equal(got, want, tolerance = 1e-10)
})

test_that("LogPrior returns NULL when the log-prior is unavailable", {
  Data <- list(mon.names = "LL")
  expect_null(LogPrior(matrix(1:5, 5, 1), Data, 1:5))
  expect_null(LogPrior(NULL, Data, 1:5))
  # length mismatch between Monitor and Dev
  Data2 <- list(mon.names = "LP")
  expect_null(LogPrior(matrix(1:5, 5, 1), Data2, 1:4))
})

test_that("LaplacesDemon stores an unbiased LML when LP is monitored", {
  d <- 2
  sdp <- 2.5
  A <- matrix(c(1, 0.8, 0, 0.5), d, d)
  P <- solve(A %*% t(A) + diag(1e-2, d))
  mu <- c(0.6, -0.3)
  S <- diag(sdp^2, d)
  Q <- P + solve(S)
  Sp <- solve(Q)
  logZ <- -0.5 * as.numeric(determinant(S)$modulus) -
    0.5 * as.numeric(determinant(Q)$modulus) -
    0.5 * as.numeric(t(mu) %*% P %*% mu) +
    0.5 * as.numeric(t(P %*% mu) %*% Sp %*% (P %*% mu))
  Model <- function(parm, Data) {
    z <- parm - Data$mu
    LL <- -0.5 * sum(z * (Data$P %*% z))
    LP <- LL + sum(dnorm(parm, 0, Data$sdp, log = TRUE))
    list(LP = LP, Dev = -2 * LL, Monitor = c(LP = LP), yhat = 0,
         parm = parm)
  }
  Data <- list(mu = mu, P = P, sdp = sdp, N = d, mon.names = "LP",
               parm.names = c("a", "b"))
  set.seed(42)
  fit <- LaplacesDemon(Model, Data, c(0, 0), Covar = Sp,
                       Iterations = 4e4, Status = 4e4, Thinning = 1,
                       Algorithm = "Random-Walk Metropolis",
                       Specs = list(alpha.star = 0.234, B = NULL),
                       LogFile = "")
  expect_equal(fit$LML, logZ, tolerance = 0.15)
})

# The NSIS histogram uses a scalar bin width, so accuracy degrades when the
# posterior is correlated. cov.prob sets the bin coverage the width is tuned
# to; a higher target gives wider bins and less error on correlated targets.

correlated_case <- function(rho, seed, n = 2e5, d = 2, sdp = 2.5) {
  A <- matrix(c(1, rho, 0, 1 - abs(rho) / 2), d, d)
  P <- solve(A %*% t(A) + diag(1e-2, d))
  mu <- c(0.6, -0.3)
  S <- diag(sdp^2, d)
  Q <- P + solve(S)
  Sp <- solve(Q)
  mup <- as.numeric(Sp %*% (P %*% mu))
  logZ <- -0.5 * as.numeric(determinant(S)$modulus) -
    0.5 * as.numeric(determinant(Q)$modulus) -
    0.5 * as.numeric(t(mu) %*% P %*% mu) +
    0.5 * as.numeric(t(P %*% mu) %*% Sp %*% (P %*% mu))
  set.seed(seed)
  theta <- mup + matrix(rnorm(n * d), n, d) %*% chol(Sp)
  LL <- apply(theta, 1, function(z) {
    u <- z - mu
    -0.5 * sum(u * (P %*% u))
  })
  LP <- apply(theta, 1, function(z) {
    -0.5 * sum(z * solve(S, z)) -
      0.5 * as.numeric(determinant(S)$modulus) - 0.5 * d * log(2 * pi)
  })
  list(theta = theta, LL = LL, LP = LP, logZ = logZ)
}

test_that("cov.prob defaults to 0.9", {
  expect_identical(formals(LML)$cov.prob, 0.9)
})

test_that("cov.prob is validated", {
  cs <- correlated_case(0.4, 11, n = 1000)
  expect_error(
    LML(theta = cs$theta, LL = cs$LL, LP = cs$LP, method = "NSIS",
        cov.prob = 1),
    "cov.prob must be in \\(0, 1\\)"
  )
  expect_error(
    LML(theta = cs$theta, LL = cs$LL, LP = cs$LP, method = "NSIS",
        cov.prob = 0),
    "cov.prob must be in \\(0, 1\\)"
  )
  expect_error(
    LML(theta = cs$theta, LL = cs$LL, LP = cs$LP, method = "NSIS",
        cov.prob = -0.1),
    "cov.prob must be in \\(0, 1\\)"
  )
  expect_error(
    LML(theta = cs$theta, LL = cs$LL, LP = cs$LP, method = "NSIS",
        cov.prob = c(0.5, 0.9)),
    "cov.prob must be a single finite value"
  )
  expect_error(
    LML(theta = cs$theta, LL = cs$LL, LP = cs$LP, method = "NSIS",
        cov.prob = NA_real_),
    "cov.prob must be a single finite value"
  )
  expect_error(
    LML(theta = cs$theta, LL = cs$LL, LP = cs$LP, method = "NSIS",
        cov.prob = Inf),
    "cov.prob must be a single finite value"
  )
})

test_that("cov.prob does not affect methods that do not use a histogram", {
  cs <- correlated_case(0.4, 12, n = 1e5)
  # HME ignores cov.prob entirely
  a <- LML(LL = cs$LL, method = "HME")$LML
  b <- LML(LL = cs$LL, method = "HME", cov.prob = 0.5)$LML
  expect_identical(a, b)
  # GD ignores it too
  Modes <- colMeans(cs$theta)
  Covar <- cov(cs$theta)
  g1 <- LML(Modes = Modes, theta = cs$theta, LL = cs$LL, LP = cs$LP,
            Covar = Covar, method = "GD")$LML
  g2 <- LML(Modes = Modes, theta = cs$theta, LL = cs$LL, LP = cs$LP,
            Covar = Covar, method = "GD", cov.prob = 0.5)$LML
  expect_equal(g1, g2, tolerance = 1e-12)
})

test_that("the new default improves accuracy on a correlated posterior", {
  # rho = 0.8 gives cond(posterior covariance) around 8, where the scalar bin
  # width is a poor fit. The default should be materially closer to truth
  # than the old 0.5, averaged over seeds to remove Monte Carlo noise.
  rho <- 0.8
  errs <- sapply(1:3, function(s) {
    cs <- correlated_case(rho, 600 + s)
    c(
      default = LML(theta = cs$theta, LL = cs$LL, LP = cs$LP,
                    method = "NSIS")$LML - cs$logZ,
      old = LML(theta = cs$theta, LL = cs$LL, LP = cs$LP,
                method = "NSIS", cov.prob = 0.5)$LML - cs$logZ
    )
  })
  err_default <- mean(errs["default", ])
  err_old <- mean(errs["old", ])
  # Old behaviour is biased low by roughly 0.3 nats; the default should cut
  # that by at least half.
  expect_lt(err_old, -0.2)
  expect_gt(err_default, err_old)
  expect_lt(abs(err_default), abs(err_old) / 2)
})

test_that("the default does not degrade an isotropic target", {
  cs <- correlated_case(0, 13)
  err <- LML(theta = cs$theta, LL = cs$LL, LP = cs$LP,
             method = "NSIS")$LML - cs$logZ
  expect_lt(abs(err), 0.05)
})

test_that("cov.prob is monotone: larger coverage reduces correlated bias", {
  cs <- correlated_case(0.8, 14)
  e <- sapply(c(0.5, 0.9), function(cp)
    LML(theta = cs$theta, LL = cs$LL, LP = cs$LP, method = "NSIS",
        cov.prob = cp)$LML - cs$logZ)
  expect_gt(e[2], e[1])
})
