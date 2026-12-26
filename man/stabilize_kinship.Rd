\name{stabilize_kinship}
\alias{stabilize_kinship}
\title{Symmetrize and rescale a kinship matrix}
\usage{
stabilize_kinship(K, eps = 1e-6, scale = TRUE)
}
\arguments{
  \item{K}{Square numeric kinship matrix with the same sample order on
  both axes.}
  \item{eps}{Numeric constant added to each diagonal entry after
  symmetrization. Use zero to leave the diagonal unchanged before scaling.}
  \item{scale}{Logical. Divide by the mean diagonal when it is finite
  and positive.}
}
\description{
Averages \code{K} with its transpose, adds \code{eps} to the diagonal
and optionally rescales the result. A small diagonal addition can improve
conditioning but does not ensure that every input becomes positive definite.
}
\value{
A symmetric numeric matrix of the same dimensions as \code{K}.
}
\seealso{\code{\link{kinship_vanraden}}, \code{\link{prepare_mixfunmap_inputs}}}
\examples{
K <- matrix(c(2, 0.41, 0.39, 1), 2, 2)
stabilize_kinship(K)
stabilize_kinship(K, eps = 0, scale = FALSE)
}
