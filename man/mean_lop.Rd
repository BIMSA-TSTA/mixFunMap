\name{mean_lop}
\alias{mean_lop}
\title{Construct a Legendre polynomial mean function}
\usage{
mean_lop(degree = "auto", criterion = c("BIC", "AIC"),
         degree_candidates = 1:6, scale_index = TRUE)
}
\arguments{
  \item{degree}{Fixed non-negative integer order or \code{"auto"} to
  select an order from the population mean trajectory.}
  \item{criterion}{Information criterion to minimize for automatic
  selection. The default is BIC.}
  \item{degree_candidates}{Candidate polynomial orders for automatic
  selection. Orders must be non-negative and smaller than the number
  of finite time-specific phenotype means.}
  \item{scale_index}{Logical. Rescale measurement times to \eqn{[-1,1]}
  before computing the basis. See \code{\link{lop_basis}}.}
}
\description{
Represents a trajectory as a linear combination of Legendre polynomials
from order zero to the specified or selected degree.
}
\details{
When passed directly to \code{\link{fit_mixfunmap}}, automatic selection
fits each candidate by least squares to the phenotype means across samples
at each time. The selected degree is fixed for the subsequent scan.
Inspect \code{fit$mean$degree} and \code{fit$mean$model_selection} for
the chosen degree and the comparison table. Use \code{\link{mean_auto}}
to compare polynomial and sigmoid curves.
}
\value{
For a fixed degree \eqn{d}, a \code{mixfunmap_mean} object with
\eqn{d+1} coefficients named from \code{L0} upwards. For \code{"auto"},
a \code{mixfunmap_mean_auto} specification resolved during fitting.
}
\seealso{\code{\link{lop_basis}}, \code{\link{compare_mean_models}}}
\examples{
model <- mean_lop(degree = 2)
model$par_names
model$mu(c(1, 0.5, -0.1), 0:4)
choice <- mean_lop(degree_candidates = 2:5, criterion = "BIC")
}
