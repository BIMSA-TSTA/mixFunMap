\name{gompertz_jac}
\alias{gompertz_jac}
\title{Evaluate the Jacobian of the Gompertz curve}
\usage{
gompertz_jac(theta, time)
}
\arguments{
  \item{theta}{Numeric vector in the order \code{A} (positive asymptote),
  \code{K} (positive rate) and \code{T0} (inflection time).}
  \item{time}{Numeric vector of measurement times.}
}
\description{
Computes the partial derivatives of \code{\link{gompertz_mu}} with respect
to the three trajectory parameters. These derivatives determine the
local linear approximation used in fitting the curve.
}
\details{
With \eqn{z = \exp[-K(t-T_0)]} and \eqn{\mu = A \exp(-z)}, the
three entries for time \eqn{t} are
\deqn{\exp(-z),\quad \mu z(t-T_0),\quad -\mu z K.}
The function evaluates these expressions with the same numerical bounds
as \code{\link{gompertz_mu}}.
}
\value{
A numeric matrix with one row per measurement time and three columns
named \code{A}, \code{K} and \code{T0}, in that order.
}
\seealso{\code{\link{gompertz_mu}}, \code{\link{mean_gompertz}}}
\examples{
theta <- c(A = 10, K = 0.8, T0 = 5)
J <- gompertz_jac(theta, time = c(2, 5, 8))
J[, "T0"]
}
