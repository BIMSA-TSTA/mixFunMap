\name{gompertz_mu}
\alias{gompertz_mu}
\title{Evaluate the three-parameter Gompertz curve}
\usage{
gompertz_mu(theta, time)
}
\arguments{
  \item{theta}{Numeric vector in the order \code{A} (positive asymptote),
  \code{K} (positive rate) and \code{T0} (inflection time).}
  \item{time}{Numeric vector of measurement times.}
}
\description{
Computes the expected trajectory at the supplied measurement times.
\deqn{\mu(t) = A \exp\{-\exp[-K(t-T_0)]\}.}
At the inflection time the mean is \eqn{A/e} and the slope is
\eqn{AK/e}.
}
\details{
For numerical stability, the function bounds \code{A} and \code{K} below
by \code{1e-8} and limits \eqn{-K(t-T_0)} to the interval from -60 to 60.
}
\value{
A numeric vector of length \code{length(time)}, in the input time order.
}
\seealso{\code{\link{gompertz_jac}}, \code{\link{mean_gompertz}}}
\examples{
theta <- c(A = 10, K = 0.8, T0 = 5)
gompertz_mu(theta, time = c(2, 5, 8))
}
