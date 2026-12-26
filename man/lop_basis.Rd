\name{lop_basis}
\alias{lop_basis}
\title{Evaluate a Legendre polynomial basis}
\usage{
lop_basis(index, degree, scale_index = TRUE)
}
\arguments{
  \item{index}{Finite numeric measurement times.}
  \item{degree}{Non-negative integer giving the highest polynomial order.}
  \item{scale_index}{Logical. Rescale the range of \code{index} to
  \eqn{[-1,1]} before evaluating the polynomials. A constant index is
  mapped to zero. Set to \code{FALSE} to use the supplied values directly.}
}
\description{
Computes the Legendre polynomials of orders zero through \code{degree}.
The constant column contains ones. The next two columns, when requested,
are \eqn{x} and \eqn{(3x^2-1)/2}, with \eqn{x} on the chosen scale.
}
\details{
Each call with \code{scale_index = TRUE} uses the range of that call's
index. To compare different sets of times on one scale, transform both
sets using the same limits and specify \code{scale_index = FALSE}.
}
\value{
A numeric matrix with one row per measurement and \code{degree + 1}
columns named \code{L0}, \code{L1} and so on in ascending order.
}
\seealso{\code{\link{mean_lop}}}
\examples{
B <- lop_basis(c(0, 5, 10), degree = 2)
B
drop(B \%*\% c(1, 0.5, -0.1))
}
