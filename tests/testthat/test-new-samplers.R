# Tests for the Barker proposal (Livingstone & Zanella, 2022) and
# generalized HMC (Horowitz 1991 partial momentum refreshment, with
# ChEES step-size adaptation from Hoffman, Radul, & Sountsov 2021 /
# Hoffman & Sountsov 2022 when epsilon=NULL).

ns_norm_model <- function(parm, Data) {
  lp <- sum(dnorm(parm, 0, 1, log = TRUE))
  list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
}

ns_run <- function(fname, Model, LIV, Specs, n, thin, seed, init = NULL) {
  set.seed(seed)
  Data <- list(parm.names = paste0("x", seq_len(LIV)), mon.names = "LP", N = 1)
  if (is.null(init)) init <- rep(0, LIV)
  nr <- floor(n / thin) + 1
  getFromNamespace(fname, "LaplacesDemon")(
    Model = Model, Data = Data, Iterations = n, Status = 1e9, Thinning = thin,
    Specs = Specs, Acceptance = 0, Dev = matrix(NA_real_, nr, 1),
    DiagCovar = matrix(NA_real_, 1, LIV), LIV = LIV,
    Mon = matrix(NA_real_, nr, 1), Mo0 = Model(init, Data), ScaleF = 1,
    thinned = matrix(NA_real_, nr, LIV),
    Debug = list(DB.chol = FALSE, DB.Model = FALSE), LogFile = ""
  )
}

test_that(".mcmcbarker recovers N(0, I_3) moments with fixed epsilon", {
  skip_on_cran()
  n <- 60000
  out <- ns_run(".mcmcbarker", ns_norm_model, 3,
                list(A = 1e7, alpha.star = 0.574, delta = 1, epsilon = 1),
                n, 10, 101)
  X <- out$thinned[-1, ]
  expect_true(all(is.finite(X)))
  expect_equal(unname(colMeans(X)), rep(0, 3), tolerance = 1)
  expect_equal(unname(apply(X, 2, var)), rep(1, 3), tolerance = 0.1)
  expect_gt(out$Acceptance / n, 0.5)
})

test_that(".mcmcbarker recovers N(0, I_3) moments with adapted epsilon", {
  skip_on_cran()
  n <- 60000
  out <- ns_run(".mcmcbarker", ns_norm_model, 3,
                list(A = 5000, alpha.star = 0.574, delta = 1, epsilon = NULL),
                n, 10, 202)
  X <- out$thinned[-1, ]
  expect_equal(unname(colMeans(X)), rep(0, 3), tolerance = 1)
  expect_equal(unname(apply(X, 2, var)), rep(1, 3), tolerance = 0.12)
  # adaptation targets alpha.star and then freezes
  expect_gt(out$Acceptance / n, 0.4)
  expect_lt(out$Acceptance / n, 0.75)
  eps <- out$DiagCovar[, 1]
  expect_equal(eps[nrow(out$DiagCovar)], eps[floor(5000 / 10) + 2])
})

test_that(".mcmcbarker handles heterogeneous scales (its selling point)", {
  skip_on_cran()
  sds <- c(0.1, 1, 10)
  het_model <- function(parm, Data) {
    lp <- sum(dnorm(parm, 0, sds, log = TRUE))
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  n <- 400000
  out <- ns_run(".mcmcbarker", het_model, 3,
                list(A = 10000, alpha.star = 0.574, delta = 1, epsilon = NULL),
                n, 80, 3931)
  X <- out$thinned[-1, ]
  v <- unname(apply(X, 2, var))
  # the gradient-informed signs saturate, so one epsilon works for all
  # three scales; the widest coordinate mixes slowest, allow more slack
  expect_equal(v[1], 0.01, tolerance = 0.2)
  expect_equal(v[2], 1, tolerance = 0.15)
  expect_equal(v[3], 100, tolerance = 0.3)
  expect_gt(out$Acceptance / n, 0.4)
})

ns_cor_setup <- function() {
  Sig <- matrix(c(1, 0.8, 0.8, 1), 2)
  Si <- solve(Sig)
  Model <- function(parm, Data) {
    lp <- -0.5 * as.numeric(t(parm) %*% Si %*% parm)
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  list(Sig = Sig, Model = Model)
}

test_that(".mcmcghmc recovers a correlated bivariate normal, fixed epsilon", {
  skip_on_cran()
  s <- ns_cor_setup()
  n <- 30000
  out <- ns_run(".mcmcghmc", s$Model, 2,
                list(epsilon = 0.5, Lmax = 10, alpha = 0.9, A = 1e7),
                n, 5, 404)
  X <- out$thinned[-1, ]
  expect_true(all(is.finite(X)))
  expect_equal(unname(colMeans(X)), c(0, 0), tolerance = 1)
  expect_equal(cov(X), s$Sig, tolerance = 0.08)
  expect_gt(out$Acceptance / n, 0.8)
  # fixed epsilon: no adaptation, DiagCovar constant
  expect_true(all(out$DiagCovar == 0.5))
})

test_that(".mcmcghmc with ChEES adaptation recovers the correlated normal", {
  skip_on_cran()
  s <- ns_cor_setup()
  n <- 30000
  out <- ns_run(".mcmcghmc", s$Model, 2,
                list(epsilon = NULL, Lmax = 10, alpha = 0.9, A = 5000),
                n, 5, 505)
  X <- out$thinned[-1, ]
  expect_equal(unname(colMeans(X)), c(0, 0), tolerance = 1)
  expect_equal(cov(X), s$Sig, tolerance = 0.1)
  # ChEES-tuned epsilon lands in a sensible range with good acceptance
  eps <- out$DiagCovar[nrow(out$DiagCovar), 1]
  expect_gt(eps, 0.05)
  expect_lt(eps, 2)
  expect_gt(out$Acceptance / n, 0.65)
  expect_lt(out$Acceptance / n, 0.98)
  # frozen after the adaptation window
  d <- out$DiagCovar[, 1]
  expect_equal(d[length(d)], d[floor(5000 / 5) + 2])
})

test_that(".mcmcghmc with alpha=0 (fresh momentum) still samples correctly", {
  skip_on_cran()
  s <- ns_cor_setup()
  n <- 30000
  out <- ns_run(".mcmcghmc", s$Model, 2,
                list(epsilon = 0.5, Lmax = 10, alpha = 0, A = 1e7),
                n, 5, 606)
  X <- out$thinned[-1, ]
  expect_equal(unname(colMeans(X)), c(0, 0), tolerance = 1)
  expect_equal(cov(X), s$Sig, tolerance = 0.1)
  expect_gt(out$Acceptance / n, 0.8)
})

test_that(".mcmcghmc with Lmax=1, alpha=0 behaves like 1-step HMC", {
  skip_on_cran()
  n1_model <- function(parm, Data) {
    lp <- dnorm(parm[1], 0, 1, log = TRUE)
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  n <- 30000
  out <- ns_run(".mcmcghmc", n1_model, 1,
                list(epsilon = 0.5, Lmax = 1, alpha = 0, A = 1e7),
                n, 5, 707)
  x <- out$thinned[-1, 1]
  expect_equal(mean(x), 0, tolerance = 1)
  expect_equal(var(x), 1, tolerance = 0.1)
  # 1-step HMC on N(0,1) with eps=0.5: energy error is tiny, acc ~ 0.99
  expect_gt(out$Acceptance / n, 0.95)
})

test_that(".mcmcghmc ChEES adaptation works across target scales", {
  skip_on_cran()
  wide_model <- function(parm, Data) {
    lp <- dnorm(parm[1], 0, 5, log = TRUE)
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  n <- 30000
  out <- ns_run(".mcmcghmc", wide_model, 1,
                list(epsilon = NULL, Lmax = 10, alpha = 0.9, A = 5000),
                n, 5, 811)
  x <- out$thinned[-1, 1]
  expect_equal(mean(x), 0, tolerance = 1)
  expect_equal(var(x), 25, tolerance = 0.15)
  expect_gt(out$Acceptance / n, 0.65)
})

test_that("LaplacesDemon validates Barker and gHMC Specs", {
  # LaplacesDemon checks the exact component order LP/Dev/Monitor/yhat/parm
  Model <- function(parm, Data) {
    lp <- sum(dnorm(parm, 0, 1, log = TRUE))
    list(LP = lp, Dev = -2 * lp, Monitor = lp, yhat = 0, parm = parm)
  }
  Data <- list(parm.names = "x1", mon.names = "LP", N = 1)
  ld <- function(alg, specs) {
    LaplacesDemon(Model, Data = Data, Initial.Values = 0,
                  Iterations = 100, Status = 1e9, Thinning = 1,
                  Algorithm = alg, Specs = specs, LogFile = "")
  }
  # malformed specs error cleanly
  expect_error(ld("Barker", 42), "not a list", fixed = TRUE)
  expect_error(ld("Barker", list(A = 100)), "incorrect", fixed = TRUE)
  expect_error(ld("gHMC", "nope"), "not a list", fixed = TRUE)
  expect_error(ld("gHMC", list(epsilon = 0.1)), "incorrect", fixed = TRUE)
  # missing Specs uses defaults without error
  expect_no_error(LaplacesDemon(Model, Data = Data, Initial.Values = 0,
    Iterations = 100, Status = 1e9, Thinning = 1,
    Algorithm = "Barker", LogFile = ""))
  expect_no_error(LaplacesDemon(Model, Data = Data, Initial.Values = 0,
    Iterations = 100, Status = 1e9, Thinning = 1,
    Algorithm = "gHMC", LogFile = ""))
  # explicit defaults are valid, and clamping works
  expect_no_error(ld("Barker",
    list(A = 1e7, alpha.star = 0.574, delta = 1, epsilon = NULL)))
  expect_no_error(ld("gHMC",
    list(epsilon = NULL, Lmax = 10, alpha = 0.9, A = 1e7)))
  f <- ld("gHMC", list(epsilon = 0.1, Lmax = 10, alpha = 1.5, A = 1e7))
  expect_lt(f$Specs$alpha, 1)
  expect_equal(f$Algorithm, "Generalized Hamiltonian Monte Carlo")
  b <- ld("Barker", list(A = 1e7, alpha.star = 0.574, delta = 1, epsilon = 0.5))
  expect_equal(b$Algorithm, "Barker Proposal")
})