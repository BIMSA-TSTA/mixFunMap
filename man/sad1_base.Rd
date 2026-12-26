\name{sad1_base}
\alias{sad1_base}
\title{Construct a first-order structured antedependence covariance matrix}
\usage{
sad1_base(phi, n_time, phi_upper = 0.98)
}
\arguments{
  \item{phi}{Numeric dependence coefficient. The function constrains
  it to lie between \code{1e-4} and the effective upper bound.}
  \item{n_time}{Positive integer number of ordered measurements.}
  \item{phi_upper}{Upper bound for \code{phi}, itself restricted to the
  interval from 0.5 to 10.}
}
\description{
Returns the SAD(1) covariance matrix for unit innovation variance.
The first marginal variance is one and later variances accumulate
contributions from previous innovations.
}
\details{
For \eqn{v_1=1} and \eqn{v_i=1+\phi^2 v_{i-1}}, the entry at
\eqn{i \le j} is \eqn{\phi^{j-i} v_i}. The lower triangle follows
by symmetry. The exponent counts measurement steps regardless of the
time between observations.
}
\value{
A symmetric numeric matrix with \code{n_time} rows and columns.
}
\seealso{\code{\link{residual_sad1}}, \code{\link{compare_residual_models}}}
\examples{
S <- sad1_base(phi = 0.5, n_time = 4)
diag(S)
sad1_base(phi = 1, n_time = 4, phi_upper = 1)
}
