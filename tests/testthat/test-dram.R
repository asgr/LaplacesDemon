# Regression tests for delayed-rejection correctness in .mcmcdram / .mcmcdrm:
# second-stage acceptance ratio (Mira 2001) and saved-state consistency.

dram_data <- list(parm.names = "x", mon.names = "x", N = 1)

run_dr <- function(Model, Mo0, seed, n, s1, sampler) {
  set.seed(seed)
  sampler(
    Model = Model, Data = dram_data, Iterations = n, Status = 1e9,
    Thinning = 1, Specs = list(Adaptive = 1e9, Periodicity = 1e9),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, 1, 1), LIV = 1,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Mo0, ScaleF = 1,
    thinned = matrix(NA_real_, n + 1, 1), tuning = 1,
    VarCov = matrix(s1^2, 1, 1),
    Debug = list(DB.chol = FALSE, DB.Model = FALSE), LogFile = ""
  )
}

model_unif <- function(parm, Data) {
  lp <- if (parm[1] > 0 && parm[1] < 1) 0 else -1e6
  list(LP = lp, Dev = -2 * lp, Monitor = parm[1], parm = parm, yhat = 0)
}

model_norm <- function(parm, Data) {
  lp <- dnorm(parm[1], 0, 1, log = TRUE)
  list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
}

for (nm in c(".mcmcdram", ".mcmcdrm")) {
  sampler <- getFromNamespace(nm, "LaplacesDemon")

  test_that(paste(nm, "never accepts a second-stage move to zero density"), {
    out <- run_dr(model_unif, model_unif(c(0.5), dram_data), 3141, 2000, 2,
                  sampler)
    x <- out$thinned[-1, 1]
    expect_equal(sum(x <= 0 | x >= 1), 0)
  })

  test_that(paste(nm, "has the correct N(0,1) stationary distribution"), {
    out <- run_dr(model_norm, model_norm(c(0), dram_data), 7717, 30000, 1.5,
                  sampler)
    x <- out$thinned[-1, 1]
    expect_equal(mean(x), 0, tolerance = 0.05)
    expect_equal(var(x), 1, tolerance = 0.05)
  })
}

test_that(".mcmcdram saves parameter, deviance, and monitor consistently", {
  # Dev is a deterministic function of parm, so any mis-saved state shows up
  out <- run_dr(model_norm, model_norm(c(0), dram_data), 4821, 500, 2,
                getFromNamespace(".mcmcdram", "LaplacesDemon"))
  expect_equal(out$Dev[-1, 1], -2 * dnorm(out$thinned[-1, 1], log = TRUE))
  expect_equal(out$Mon[-1, 1], dnorm(out$thinned[-1, 1], log = TRUE))
})

test_that(".drsecond matches the delayed-rejection formula", {
  s <- 2
  U <- chol(matrix(s^2, 1, 1))
  x <- 0.3; y <- 1.9; z <- 0.8
  lp0 <- 0; lp1 <- -1e6; lp2 <- 0
  expected <- min(0, lp2 - lp0 +
    dnorm(y, z, s, log = TRUE) - dnorm(y, x, s, log = TRUE) +
    log(-expm1(lp1 - lp2)) - log(-expm1(lp1 - lp0)))
  expect_equal(
    getFromNamespace(".drsecond", "LaplacesDemon")(x, y, z, lp0, lp1, lp2,
                                                  U, "Multivariate"),
    expected)
})

test_that(".drsecond rejects when the reverse move is surely accepted", {
  U <- chol(matrix(4, 1, 1))
  f <- getFromNamespace(".drsecond", "LaplacesDemon")
  expect_equal(f(0, 1, 0.5, 0, -1, -1, U, "Multivariate"), -Inf)
  expect_equal(f(0, 1, 0.5, -2, -1, -1.5, U, "Multivariate"), -Inf)
  expect_equal(f(0, 1, 0.5, 0, -1, -Inf, U, "Multivariate"), -Inf)
})