\name{LogPrior}
\alias{LogPrior}
\title{Log-Prior of Posterior Samples}
\description{
  The \code{LogPrior} function recovers the logarithm of the prior
  density at each posterior sample, for use with the \code{LP} argument
  of \code{\link{LML}}.
}
\usage{
LogPrior(Monitor, Data, Dev)
}
\arguments{
  \item{Monitor}{This is the matrix of monitored variables from an
    object of class \code{demonoid} or \code{pmc}, such as
    \code{Fit$Monitor}. One of its columns must be named \code{LP}.}
  \item{Data}{This is the list of data that was used to update the
    model. It supplies \code{mon.names}, which names the columns of
    \code{Monitor}.}
  \item{Dev}{This is the vector of deviances, such as
    \code{Fit$Deviance}.}
}
\details{
  The model specification function returns the unnormalized joint
  posterior \code{LP} and the deviance \code{Dev = -2 * LL}, where
  \code{LL} is the log-likelihood. Since \code{LP = LL + log(prior)},
  the log-prior is \code{LP + Dev / 2}. No additional model
  evaluations are required, because \code{LP} is recorded whenever
  \code{"LP"} is among \code{mon.names}, which is the usual convention
  in this package.

  \code{LogPrior} returns \code{NULL} when it cannot recover the
  log-prior, for instance when \code{LP} is not monitored, when
  \code{Dev} is missing, or when the lengths of \code{Monitor} and
  \code{Dev} differ. In that case \code{\link{LML}} reports that the
  prior is omitted rather than estimating the marginal likelihood
  incorrectly.

  The prior must be normalized, so that it integrates to one over the
  parameter space, for the result to be the marginal likelihood (see
  \code{\link{LML}}). If the model specification returns a prior kernel
  without its normalizing constant, the estimate is offset by that
  constant. Such an offset cancels when comparing models that share the
  same prior, which is the case in \code{\link{BayesFactor}}, but it
  does not cancel between models with different priors or
  dimensionality.
}
\value{
  \code{LogPrior} returns a vector with one element per posterior
  sample, or \code{NULL} if the log-prior cannot be recovered.
}
\author{Statisticat, LLC. \email{software@bayesian-inference.com}}
\seealso{
  \code{\link{BayesFactor}}, \code{\link{LML}},
  \code{\link{LaplacesDemon}}
}
\examples{
\dontrun{
### After updating a model with LaplacesDemon
# LP <- LogPrior(Fit$Monitor, MyData, Fit$Deviance)
# Fit$LML <- LML(theta=Fit$Posterior2, LL=-Fit$Deviance/2, LP=LP,
#      method="NSIS")$LML
}
}
\keyword{Utility}