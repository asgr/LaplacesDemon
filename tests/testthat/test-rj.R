# Regression tests for RJ:
# - the within-model scan must not use sample() on a length-1 index vector
#   (sample(k) draws from 1:k, hitting excluded params);
# - the between-models ratio must include the auxiliary birth density g(u)
#   (Green 1995 dimension matching); without it included values had
#   variance ~0.25 instead of 1 on a N(0,1) target;
# - the Bernoulli inclusion prior must align parm.p with the selectable
#   indicators (the old dbern(sel, p[selectable==1]) recycled the wrong
#   probabilities when any parameter was non-selectable);
# - initial sizes above bin.n must not crash the acceptance comparison
#   (both log-priors -Inf gave NaN), and Acceptance must stay finite when
#   the empty model is visited.
#
# Note on targets: the Model below sums dnorm over the full parameter
# vector, so each excluded (zero) parameter contributes dnorm(0) to LP.
# Enumerated truths include that factor.

rj_specs <- function(bin.n, bin.p, parm.p, selectable, selected)
  list(bin.n = bin.n, bin.p = bin.p, parm.p = parm.p,
       selectable = selectable, selected = selected)

rj_run <- function(Model, LIV, Specs, init, n, seed) {
  set.seed(seed)
  Data <- list(parm.names = paste0("p", seq_len(LIV)), mon.names = "LP", N = 1)
  getFromNamespace(".mcmcrj", "LaplacesDemon")(
    Model = Model, Data = Data, Iterations = n, Status = 1e9, Thinning = 1,
    Specs = Specs, Acceptance = 0, Dev = matrix(NA_real_, n + 1, 1),
    DiagCovar = matrix(NA_real_, 1, LIV), LIV = LIV,
    Mon = matrix(NA_real_, n + 1, 1), Mo0 = Model(init, Data),
    ScaleF = 2.381204^2 / LIV, thinned = matrix(NA_real_, n + 1, LIV),
    Debug = list(DB.Model = FALSE), LogFile = ""
  )
}

rj_norm_model <- function(parm, Data) {
  lp <- sum(dnorm(parm, 0, 1, log = TRUE))
  list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
}

# Enumerated model probabilities: Bernoulli(parm.p) on selectable
# indicators x binomial size prior on the selectable count x dnorm(0)
# per excluded parameter (from the Model convention above)
rj_model_probs <- function(parm.p, selectable, bin.n, bin.p) {
  sel <- which(selectable == 1)
  grids <- lapply(sel, function(j) 0:1)
  configs <- as.matrix(expand.grid(grids))
  w <- apply(configs, 1, function(s) {
    exp(sum(dbern(s, parm.p[sel], log = TRUE)) +
        dbinom(sum(s), bin.n, bin.p, log = TRUE) +
        (length(sel) - sum(s)) * dnorm(0, log = TRUE))
  })
  list(configs = configs, probs = w / sum(w), sel = sel)
}

test_that(".mcmcrj recovers inclusion probabilities and N(0,1) values", {
  skip_on_cran()
  spec <- rj_specs(3, 0.5, rep(0.5, 3), rep(1, 3), c(1, 0, 0))
  out <- rj_run(rj_norm_model, 3, spec, c(0.3, 0, 0), 60000, 6161)
  X <- out$thinned[-1, ]
  expect_true(all(is.finite(X)))
  expect_true(is.finite(out$Acceptance))
  e <- rj_model_probs(spec$parm.p, spec$selectable, spec$bin.n, spec$bin.p)
  p.incl <- colSums(e$configs * e$probs)  # ~0.636 each
  expect_equal(unname(colMeans(X != 0)), unname(p.incl), tolerance = 0.06)
  v <- apply(X, 2, function(cc) var(cc[cc != 0]))
  # the missing birth density gave ~0.25 here
  expect_equal(unname(v), rep(1, 3), tolerance = 0.1)
})

test_that(".mcmcrj within-model scan only touches included parameters", {
  spec <- rj_specs(2, 0.5, rep(0.5, 3), rep(1, 3), c(1, 1, 0))
  out <- rj_run(rj_norm_model, 3, spec, c(0.5, -0.3, 0), 1000, 6161)
  expect_equal(nrow(out$thinned), 1001)
  expect_true(all(is.finite(out$thinned[-1, ])))
})

test_that(".mcmcrj aligns the inclusion prior with selectable indicators", {
  skip_on_cran()
  # p2 is non-selectable (always in); parm.p[3] = 0.2 must apply to p3
  spec <- rj_specs(3, 0.5, c(0.8, 1, 0.2), c(1, 0, 1), c(1, 1, 0))
  out <- rj_run(rj_norm_model, 3, spec, c(0.3, 0.1, 0), 60000, 2719)
  X <- out$thinned[-1, ]
  e <- rj_model_probs(spec$parm.p, spec$selectable, spec$bin.n, spec$bin.p)
  p3 <- sum(e$probs[e$configs[, 2] == 1])  # ~0.40; old code gave ~0.63
  expect_equal(mean(X[, 3] != 0), p3, tolerance = 0.06)
  # the non-selectable parameter is never dropped
  expect_true(all(X[, 2] != 0))
})

test_that(".mcmcrj escapes initial sizes above bin.n without crashing", {
  spec <- rj_specs(1, 0.5, rep(0.5, 3), rep(1, 3), c(1, 1, 1))
  out <- rj_run(rj_norm_model, 3, spec, c(0.3, -0.2, 0.5), 20000, 911)
  X <- out$thinned[-1, ]
  expect_true(all(is.finite(X)))
  expect_true(is.finite(out$Acceptance))
  sizes <- rowSums(X != 0)
  expect_true(all(sizes[15001:20000] <= 1))
})

test_that(".mcmcrj matches the enumerated stationary model distribution", {
  skip_on_cran()
  spec <- rj_specs(2, 0.3, c(0.7, 0.4), c(1, 1), c(1, 0))
  out <- rj_run(rj_norm_model, 2, spec, c(0.2, 0), 100000, 5099)
  X <- out$thinned[-1, ]
  e <- rj_model_probs(spec$parm.p, spec$selectable, spec$bin.n, spec$bin.p)
  emp <- matrix(c(mean(X[, 1] == 0 & X[, 2] == 0),
                  mean(X[, 1] != 0 & X[, 2] == 0),
                  mean(X[, 1] == 0 & X[, 2] != 0),
                  mean(X[, 1] != 0 & X[, 2] != 0)), 2, 2)
  expect_lt(max(abs(emp - matrix(e$probs, 2, 2))), 0.02)
})
# Optional full-support birth distribution (Specs$birth): u ~ N(0, sd^2)
# replaces the unit-ball auxiliary u = lambda*theta[v]. The dimension-
# matching map is the identity (Jacobian 1), so birth uses -dnorm(u) and
# death +dnorm(x) in place of -log.g(u) / +log.g(x). Default (birth NULL
# or absent) must be unchanged: all tests above run without birth.

test_that(".mcmcrj normal birth recovers inclusion probabilities and N(0,1) values", {
  skip_on_cran()
  spec <- rj_specs(3, 0.5, rep(0.5, 3), rep(1, 3), c(1, 0, 0))
  spec$birth <- list(dist = "norm", sd = 1)
  out <- rj_run(rj_norm_model, 3, spec, c(0.3, 0, 0), 60000, 4817)
  X <- out$thinned[-1, ]
  expect_true(all(is.finite(X)))
  expect_true(is.finite(out$Acceptance))
  e <- rj_model_probs(spec$parm.p, spec$selectable, spec$bin.n, spec$bin.p)
  p.incl <- colSums(e$configs * e$probs)  # ~0.636 each
  expect_equal(unname(colMeans(X != 0)), unname(p.incl), tolerance = 0.06)
  v <- apply(X, 2, function(cc) var(cc[cc != 0]))
  expect_equal(unname(v), rep(1, 3), tolerance = 0.1)
  mu <- apply(X, 2, function(cc) mean(cc[cc != 0]))
  expect_true(max(abs(mu)) < 0.1)
})

test_that(".mcmcrj normal birth matches the enumerated stationary model distribution", {
  skip_on_cran()
  spec <- rj_specs(2, 0.3, c(0.7, 0.4), c(1, 1), c(1, 0))
  spec$birth <- list(dist = "norm", sd = 1)
  out <- rj_run(rj_norm_model, 2, spec, c(0.2, 0), 100000, 3547)
  X <- out$thinned[-1, ]
  e <- rj_model_probs(spec$parm.p, spec$selectable, spec$bin.n, spec$bin.p)
  emp <- matrix(c(mean(X[, 1] == 0 & X[, 2] == 0),
                  mean(X[, 1] != 0 & X[, 2] == 0),
                  mean(X[, 1] == 0 & X[, 2] != 0),
                  mean(X[, 1] != 0 & X[, 2] != 0)), 2, 2)
  expect_lt(max(abs(emp - matrix(e$probs, 2, 2))), 0.02)
})

test_that(".mcmcrj full-support birth recovers a wide N(0,3^2) target", {
  skip_on_cran()
  # The unit-ball birth can only propose |u| < 1, so large values must
  # grow by the bounded within-model walk: variance recovery is slow and
  # seed-dependent. A N(0,3^2) birth proposes on all of R directly.
  wide_model <- function(parm, Data) {
    lp <- sum(dnorm(parm, 0, 3, log = TRUE))
    list(LP = lp, Dev = -2 * lp, Monitor = lp, parm = parm, yhat = 0)
  }
  # Excluded parameters contribute dnorm(0, 0, 3), not dnorm(0, 0, 1),
  # so the inclusion truth (~0.785) differs from the N(0,1) case (~0.636)
  wide_probs <- function(parm.p, selectable, bin.n, bin.p) {
    sel <- which(selectable == 1)
    configs <- as.matrix(expand.grid(lapply(sel, function(j) 0:1)))
    w <- apply(configs, 1, function(s) {
      exp(sum(dbern(s, parm.p[sel], log = TRUE)) +
          dbinom(sum(s), bin.n, bin.p, log = TRUE) +
          (length(sel) - sum(s)) * dnorm(0, 0, 3, log = TRUE))
    })
    list(configs = configs, probs = w / sum(w))
  }
  spec <- rj_specs(3, 0.5, rep(0.5, 3), rep(1, 3), c(1, 0, 0))
  spec$birth <- list(dist = "norm", sd = 3)
  out <- rj_run(wide_model, 3, spec, c(0.3, 0, 0), 60000, 7311)
  X <- out$thinned[-1, ]
  expect_true(all(is.finite(X)))
  e <- wide_probs(spec$parm.p, spec$selectable, spec$bin.n, spec$bin.p)
  p.incl <- colSums(e$configs * e$probs)  # ~0.785 each
  expect_equal(unname(colMeans(X != 0)), unname(p.incl), tolerance = 0.06)
  v <- apply(X, 2, function(cc) var(cc[cc != 0]))
  expect_equal(unname(v), rep(9, 3), tolerance = 0.1)
  expect_gt(max(abs(X)), 3)  # full support is actually exercised
  # Same target and seed with the default unit-ball birth: births are
  # confined to (-1,1) and the within-model variance stays well below 9
  spec0 <- rj_specs(3, 0.5, rep(0.5, 3), rep(1, 3), c(1, 0, 0))
  out0 <- rj_run(wide_model, 3, spec0, c(0.3, 0, 0), 60000, 7311)
  X0 <- out0$thinned[-1, ]
  v0 <- apply(X0, 2, function(cc) var(cc[cc != 0]))
  expect_true(all(v0 < 8.5))
  expect_true(all(v > v0))
})

test_that("LaplacesDemon validates RJ Specs$birth", {
  Model <- function(parm, Data) {
    lp <- sum(dnorm(parm, 0, 1, log = TRUE))
    list(LP = lp, Dev = -2 * lp, Monitor = lp, yhat = 0, parm = parm)
  }
  Data <- list(parm.names = c("p1", "p2"), mon.names = "LP", N = 1)
  base <- rj_specs(2, 0.5, rep(0.5, 2), rep(1, 2), c(1, 0))
  ld <- function(birth) {
    spec <- base
    spec$birth <- birth
    LaplacesDemon(Model, Data = Data, Initial.Values = c(0.3, 0),
                  Iterations = 200, Status = 1e9, Thinning = 1,
                  Algorithm = "RJ", Specs = spec, LogFile = "")
  }
  bad <- list(1, "norm", list(dist = "unif", sd = 1),
              list(dist = "norm", sd = -1), list(dist = "norm", sd = 0),
              list(dist = "norm", sd = c(1, 2)),
              list(dist = "norm", sd = Inf), list(dist = "norm", sd = NA_real_),
              list(dist = "norm"), list(dist = "norm", sd = "a"))
  for (b in bad)
    expect_error(ld(b), "birth", fixed = TRUE)
  # NULL and absent birth remain valid, as does a correct specification
  expect_no_error(ld(NULL))
  spec <- base
  expect_no_error(LaplacesDemon(Model, Data = Data,
    Initial.Values = c(0.3, 0), Iterations = 200, Status = 1e9, Thinning = 1,
    Algorithm = "RJ", Specs = spec, LogFile = ""))
  expect_no_error(ld(list(dist = "norm", sd = 1)))
})
