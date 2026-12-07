# Regression tests for griddy-Gibbs helpers: failed grid points must get -Inf
# (not the current state's LP), the parallel discrete variant must evaluate AT
# the grid values (not current + grid), and parallel workers must tolerate
# model errors.

gg_data <- list(parm.names = "x", mon.names = "x", N = 1)

test_that(".mcmcggdp assigns zero density to erroring grid points", {
  Model <- function(parm, Data) {
    if (parm[1] == 0) stop("grid point 0 errors")
    lp <- dnorm(parm[1], 2, 1, log = TRUE)
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  set.seed(99)
  Mo0 <- list(LP = dnorm(2, 2, 1, log = TRUE), Dev = 0, Monitor = 0,
              parm = 2, yhat = 0)
  grid <- list(seq(-2, 6, by = 1))
  f <- getFromNamespace(".mcmcggdp", "LaplacesDemon")
  draws <- replicate(500, {
    Mo0 <<- f(Model, gg_data, 1, Mo0, grid, list(DB.Model = FALSE), "")
    Mo0$parm
  })
  expect_equal(sum(draws == 0), 0)
})

test_that(".mcmcggdpp evaluates at the discrete grid values", {
  skip_on_cran()
  Model <- function(parm, Data) {
    lp <- dnorm(parm[1], 3, 0.3, log = TRUE)
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  cl <- parallel::makeCluster(2)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterExport(cl, c("Model", "gg_data"), envir = environment())
  Mo0 <- Model(c(0), gg_data)
  grid <- list(seq(-2, 6, by = 1))
  set.seed(99)
  f <- getFromNamespace(".mcmcggdpp", "LaplacesDemon")
  draws <- replicate(100, {
    Mo0 <<- f(Model, gg_data, 1, Mo0, grid, list(DB.Model = FALSE), "", cl)
    Mo0$parm
  })
  expect_gt(mean(draws == 3), 0.8)
})

test_that(".mcmcggcpp survives an erroring grid point", {
  skip_on_cran()
  Model <- function(parm, Data) {
    if (abs(parm[1] - 1) < 0.01) stop("bad grid point")
    lp <- dnorm(parm[1], 0, 1, log = TRUE)
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  cl <- parallel::makeCluster(2)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterExport(cl, c("Model", "gg_data"), envir = environment())
  Mo0 <- Model(c(0), gg_data)
  grid <- list(seq(-3, 3, length.out = 25))
  set.seed(99)
  f <- getFromNamespace(".mcmcggcpp", "LaplacesDemon")
  draws <- replicate(50, {
    Mo0 <<- f(Model, gg_data, 1, Mo0, grid, list(DB.Model = FALSE), "", cl)
    Mo0$parm
  })
  expect_equal(length(draws), 50)
  expect_equal(mean(draws), 0, tolerance = 0.3)
})