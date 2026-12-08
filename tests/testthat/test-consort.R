# Tests for the split-Rhat diagnostics added to Consort.

consort_data <- list(parm.names = "x", mon.names = "LP", N = 1)

consort_model <- function(parm, Data) {
  lp <- dnorm(parm[1], 0, 1, log = TRUE)
  list(LP = lp, Dev = -2 * lp, Monitor = lp, yhat = 0, parm = parm)
}

run_consort_fit <- function(seed, init = 0, n = 5000) {
  set.seed(seed)
  LaplacesDemon(consort_model, consort_data, init, Iterations = n,
    Status = 1e9, Thinning = 1, Algorithm = "RWM",
    Specs = list(B = NULL), Covar = matrix(1, 1, 1), LogFile = "")
}

capture_consort <- function(...) {
  paste(capture.output(Consort(...)), collapse = "\n")
}

test_that("Consort reports single-chain split-Rhat on a converged chain", {
  fit <- run_consort_fit(4817)
  txt <- capture_consort(fit)
  expect_match(txt, "Split-Rhat")
  expect_no_match(txt, "WARNING: Split-Rhat")
  # Matches a direct call to the diagnostic
  gd <- Gelman.Diagnostic(list(fit), split = TRUE)
  expect_lt(max(gd$PSRF[, "Rhat"]), 1.01)
})

test_that("Consort flags a drifting chain via split-Rhat", {
  fit <- run_consort_fit(2287)
  # Inject a shared within-chain trend that the original PSRF misses
  fit$Posterior1[, 1] <- fit$Posterior1[, 1] +
    seq(-3, 3, length.out = nrow(fit$Posterior1))
  txt <- capture_consort(fit)
  expect_match(txt, "WARNING: Split-Rhat exceeds 1.01")
  expect_match(txt, "has not been appeased")
  expect_match(txt, "chains=list")
})

test_that("Consort computes between-chain split-Rhat and gates appeasement", {
  fit1 <- run_consort_fit(1583)
  fit2 <- run_consort_fit(5133, init = 0.2)
  txt <- capture_consort(fit1, chains = list(fit1, fit2))
  expect_match(txt, "Between-Chain Split-Rhat (2 chains)", fixed = TRUE)
  expect_no_match(txt, "WARNING: Between-chain")

  # A chain stuck at a different location must prevent appeasement
  fit3 <- fit2
  fit3$Posterior1[, 1] <- fit3$Posterior1[, 1] + 10
  txt <- capture_consort(fit1, chains = list(fit1, fit3))
  expect_match(txt, "WARNING: Between-chain split-Rhat exceeds 1.01")
  expect_match(txt, "has not been appeased")
})

test_that("Consort prepends object to chains when absent", {
  fit1 <- run_consort_fit(7311)
  fit2 <- run_consort_fit(3547, init = 0.2)
  txt <- capture_consort(fit1, chains = list(fit2))
  expect_match(txt, "prepended to chains")
  expect_match(txt, "Between-Chain Split-Rhat (2 chains)", fixed = TRUE)
})

test_that("Consort validates chains and skips split-Rhat gracefully", {
  fit <- run_consort_fit(9241)
  expect_error(Consort(fit, chains = list(1)), "class demonoid")
  # Fewer than 4 thinned samples: note instead of an error
  tiny <- fit
  tiny$Posterior1 <- tiny$Posterior1[1:3, , drop = FALSE]
  txt <- capture_consort(tiny)
  expect_match(txt, "at least 4 thinned samples")
})