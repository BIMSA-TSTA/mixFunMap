\name{logistic_jac}
\alias{logistic_jac}
\title{Evaluate the Jacobian of the logistic curve}
\usage{
logistic_jac(theta, time)
}
\arguments{
  \item{theta}{Numeric vector in the order \code{A} (positive asymptote),
  \code{K} (positive rate) and \code{T0} (inflection time).}
  \item{time}{Numeric vector of measurement times.}
}
\description{
Computes the partial derivatives of \code{\link{logistic_mu}} with respect
to the three trajectory parameters. These derivatives determine the
local linear approximation used in fitting the curve.
}
\details{
With \eqn{z = \exp[-K(t-T_0)]}, the three entries for time \eqn{t} are
\deqn{\frac{1}{1+z},\quad
      \frac{Az(t-T_0)}{(1+z)^2},\quad
      -\frac{AKz}{(1+z)^2}.}
The function evaluates these expressions with the same numerical bounds
as \code{\link{logistic_mu}}.
}
\value{
A numeric matrix with one row per measurement time and three columns
named \code{A}, \code{K} and \code{T0}, in that order.
}
\seealso{\code{\link{logistic_mu}}, \code{\link{mean_logistic}}}
\examples{
theta <- c(A = 10, K = 0.8, T0 = 5)
J <- logistic_jac(theta, time = c(2, 5, 8))
J[, "T0"]
}
