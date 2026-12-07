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