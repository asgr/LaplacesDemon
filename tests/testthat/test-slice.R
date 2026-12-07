# Regression tests for the slice sampler: interval collapse must keep the
# current point, the Nominal branch must draw uniformly over the slice and
# survive model errors at grid points.

slice_data <- list(parm.names = "x", mon.names = "x", N = 1)

run_slice <- function(Model, Mo0, seed, n, type, bounds = c(-5, 5)) {
  set.seed(seed)
  getFromNamespace(".mcmcslice", "LaplacesDemon")(
    Model = Model, Data = slice_data, Iterations = n, Status = 1e9,
    Thinning = 1,
    Specs = list(B = list(1), Bounds = list(bounds), m = list(100),
                 Type = list(type), w = list(1)),
    Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, 1, 1), LIV = 1,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Mo0, ScaleF = 1,
    thinned = matrix(NA_real_, n + 1, 1),
    Debug = list(DB.Model = FALSE), LogFile = ""
  )
}

test_that(".mcmcslice Nominal matches a discrete Gaussian target", {
  Model <- function(parm, Data) {
    lp <- dnorm(parm[1], 0, 2, log = TRUE)
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  out <- run_slice(Model, Model(c(0), slice_data), 77, 30000, "Nominal")
  x <- out$thinned[-1, 1]
  emp <- as.numeric(table(factor(x, levels = -5:5))) / length(x)
  tru <- dnorm(-5:5, 0, 2)
  tru <- tru / sum(tru)
  expect_lt(max(abs(emp - tru)), 0.01)
})

test_that(".mcmcslice Nominal survives a model that always errors", {
  Model <- function(parm, Data) stop("always fails")
  Mo0 <- list(LP = 0, Dev = 0, Monitor = 0, parm = 0, yhat = 0)
  out <- run_slice(Model, Mo0, 77, 10, "Nominal")
  expect_equal(out$thinned[-1, 1], rep(0, 10))
})

test_that(".mcmcslice Continuous stays in bounded support", {
  Model <- function(parm, Data) {
    lp <- if (abs(parm[1]) < 0.5) 0 else -1e6
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  out <- run_slice(Model, Model(c(0), slice_data), 313, 3000, "Continuous",
                   bounds = c(-Inf, Inf))
  x <- out$thinned[-1, 1]
  expect_equal(sum(abs(x) >= 0.5), 0)
  expect_equal(var(x), 1 / 12, tolerance = 0.1)
})