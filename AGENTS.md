# AGENTS.md — LaplacesDemon

Guidance for AI assistants and contributors working on this package. It records
what has already been checked, so the same audits are not repeated, and it
flags the areas where the code is most likely to be wrong.

## What this package is

`LaplacesDemon` is a self-contained environment for Bayesian inference with
many MCMC samplers, written in base R with no C++ backends. Version 17.0.0,
MIT licensed, `Depends: R (>= 3.0.0)`.

**MIT licensing constrains dependencies.** GPL-3 packages (e.g. `ernest` for
nested sampling) cannot go in `Imports`, only `Suggests` with a
`requireNamespace()` guard.

## Repository conventions

- **Approximately 229 files use CRLF and 112 use LF.** The split does not follow
  directories: `R/LML.R` is LF while `R/PMC.R`, `man/LML.Rd` and `NAMESPACE` are
  CRLF. Match the line endings of the file you edit, or the diff becomes the
  whole file. `git diff --check` reports every CRLF line as "trailing
  whitespace"; that is the repository's own state, not an error you introduced.
- `CHANGELOG` is handwritten, reverse-chronological, wrapped at about 76
  columns, indented by 11 spaces. Entries carry a date and a short label
  (`New feature:`, `Fix:`, `Fixed (MAJOR)`, `Change:`).
- R code uses 5-space indentation and `<-` for assignment, and closes blocks
  with `}` on the line after the body. Match the surrounding style rather than
  tidying it.
- Man pages are hand-maintained Rd, not roxygen. Validate with
  `tools::checkRd("man/File.Rd")`. Avoid `\eqn{}` inside `\item{}` when the
  expression contains `|` or `\textbf`; it parses inconsistently. Plain text
  math is safer.
- The `demonoid` object and `Model`/`Data` conventions are load-bearing. A model
  returns `list(LP, Dev, Monitor, yhat, parm)`, with `Dev = -2 * LL`. Do not
  change this contract.

## Workflow

- Load and test with `devtools::load_all()` then `testthat::test_dir()`.
  `development.R` holds the maintainer's `check`/`build` invocations.
- Suite: 38 test files, 0 failures expected. There are about 22 `skip_on_cran()`
  skips in the sampler tests, and two pre-existing warnings
  (`test-ahmc.R:15`, `test-ohss.R:35`, "non-empty data for zero-extent
  matrix"). Neither is a regression.
- Full suite runs take several minutes. Prefer `test_file()` on the relevant
  file while iterating.
- Many samplers are slow enough that a full run in one `Rscript` call will
  exceed a two-minute tool timeout. Write output to a file and read it back, or
  expect background execution.

## Samplers: status and practical behaviour

Dispatch is a long `if`/`else if` chain in `R/LaplacesDemon.R` keyed on the
`Algorithm` argument (89 matched literals; short codes such as `DRAM` are
expanded to full names early). Each sampler is a `.mcmc*` function taking the
same positional signature.

**A major audit in 2026-12 fixed real bugs in a large fraction of the
samplers.** Do not assume a sampler is correct because it runs. The fixes below
were all verified by simulation against analytic targets; the CHANGELOG dates
2026-12-07 describe the exact failure modes and are the best reference.

Samplers where MAJOR correctness bugs were found and fixed:

| Sampler | What was wrong |
|---|---|
| RJ | Missing birth density in the between-model ratio; birth depended on the sweep; Bernoulli prior indexed wrongly; size prior counted non-selectable parameters |
| IM | Independence ratio omitted the prior/proposal terms |
| INCA | Adaptation buffer recorded the stale rather than current state |
| OHSS, AFSS | Failed or non-finite proposal handling |
| Griddy-Gibbs (`ggcp`, `ggdp`, `ggcpp`) | Multiple defects |
| MCMCMC | Coolest chain state not re-saved after half of accepted swaps; stale proposal matrix exported to workers |
| Slice | Interval collapse accepted a below-slice point; nominal branch weighted by density instead of uniform; infinite loop when no grid point in slice |
| RAM | Adaptation factored the *old* covariance rather than the updated one |
| SGLD | Injected noise did not have the documented standard deviation |
| Refractive | Accumulated reference state |
| HMCDA | Acceptance used the proposed rather than current values |
| MALA, Barker | Incomplete Hastings correction for the asymmetric proposal |
| AIES | Stretch variable drawn wrongly |
| DRAM, DRM | Delayed-rejection acceptance ratios |
| UESS | Parenthesis bug (`abs(x < eps)` vs `abs(x) < eps`) that truncated shrinkage |

Samplers verified by moment recovery after the audit: CHARM, RSS, SMWG, pCN,
Barker, gHMC. Tests exist for most samplers; files are named `test-<short>.R`.
CHARM, RSS, SMWG and pCN have dedicated verification tests; the remaining
samplers have smoke or regression tests, which is weaker evidence.

Practical notes learned from that work:

- **`ESS` is both a function and an algorithm name.** `Algorithm="ESS"` is the
  elliptical slice sampler; `ESS()` computes effective sample size. Confusing
  them wastes time.
- Several samplers need `Covar` while others treat it as tuning, and the
  initial-settings block branches on this. A sampler placed in the wrong group
  silently gets the wrong proposal scaling.
- `options(warn=2)` is set during the main loop, so any warning inside `Model`
  becomes an error. Models must not warn.
- `Specs` is validated per algorithm with `stop()` on a bad list, but many
  checks print a `cat()` notice and silently substitute a default instead.
  Read the branch, do not assume your `Specs` were honoured.

## Evidence and model comparison

`LML` has four methods; the estimand is `Z = integral L(theta) pi(theta)`.

- **GD** and **NSIS** require `LP` (the log-prior). Without it they estimate
  `integral L dtheta`, dropping the prior probability of the posterior region.
  The bias is `-log integral g pi`, which grows as `(d/2) log(2 pi sigma_pi^2)`.
  It cancels in `BayesFactor` when models share a prior, but not across prior
  widths or dimensionality. `LogPrior(Monitor, Data, Dev)` recovers `LP` from
  stored output as `LP + Dev/2`, with no extra model evaluations.
- **HME** needs no `LP`, because the identity `E[1/L] = 1/Z` is taken over the
  posterior. It is nonetheless a poor estimator (heavy tails, no guarantee of
  finite variance) and the documentation advises against it.
- **LME** takes the prior through `LP` in the model specification, so an
  *unnormalised* prior kernel offsets the result by the missing constant, even
  though the algebra looks right.
- **NSIS** is the default and the one to use. Its accuracy depends on posterior
  correlation relative to its histogram bin width. `cov.prob` (default 0.9)
  controls this; 0.5 was the old hard-coded value. Residual bias is around
  -0.15 nats for strongly correlated posteriors. `NSIS` computes a confidence
  interval internally and does not return it, so there is no error estimate.

Internal callers (`LaplacesDemon`, `Combine`, `PMC`, `IterativeQuadrature`,
`LaplaceApproximation`, `VariationalBayes`) all pass `LP`. `LaplacesDemon.hpc`
inherits it by calling `LaplacesDemon`.

## Nested sampling: do not add it without new evidence

This was investigated and the conclusion was **not to implement nested
sampling in this package**. The reasons, so they need not be re-derived:

- Cost is algorithmically bounded. Total iterations are approximately
  `nlive * H`, where `H = KL(posterior || prior)` in nats. Measured on a
  seven-parameter ProSpect SED fit (20 bands, ~9 ms per likelihood): H was
  about 42 nats. At `nlive = 500` that is ~2e4 iterations, and at the 5-6
  evaluations per iteration that slice-based samplers need, ~1e5 likelihood
  calls. On one core that is roughly 15-20 minutes, before parallelisation.
- This applies to any implementation. `ernest`'s extra weakness is
  implementation detail (no parallel or batched evaluation, no dynamic nested
  sampling, a weak default sampler, and its best sampler needs an optional
  dependency), not the algorithm.
- `LML` already provides the evidence from samples that were needed anyway.
- Nested sampling adds no posterior information beyond the existing samplers.

If this is ever revisited, the missing piece is batch evaluation of the
likelihood across an existing cluster, which is what would make it competitive
on expensive models. Record any new timing evidence in the CHANGELOG rather
than reopening the question from scratch.

## Verification recipes

Use analytic targets with known closed forms; there is no need to compare
against another sampler's output.

- **Moments**: correlated Gaussians let you check mean and covariance exactly.
- **Evidence**: Gaussian likelihood times Gaussian prior gives a closed-form
  `log Z`. Draw from the exact posterior rather than from MCMC so the comparison
  is free of chain error.
- **Constants must be checked, not assumed.** Two real bugs in this area were
  only caught by comparing against an explicitly computed constant: an
  unnormalised prior kernel (which offset `LME` by exactly
  `-(d/2) log(2 pi) - log|S|/2`), and a hand-derived `log Z` formula with a sign
  error that made correct code look wrong. Verify the reference value by an
  independent route (grid quadrature in low dimensions) before concluding that
  the package is at fault.
- `dmvn` and related densities are correctly normalised; that has been checked.
  Do not suspect the distributions layer first.