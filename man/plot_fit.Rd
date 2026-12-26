\name{plot_fit}
\alias{plot_fit}
\title{Plot observed and fitted trajectories in a single environment}
\usage{
plot_fit(fit, samples = NULL, observed_col = "grey70",
         fitted_col = "#1f77b4", add_mean = TRUE, ...)
}
\arguments{
  \item{fit}{A single-environment fit from \code{\link{fit_mixfunmap}}.}
  \item{samples}{Integer positions in the aligned phenotype columns.
  By default the plot shows the first 25 samples or all samples if fewer
  are available. Positions outside the fitted sample range are ignored.}
  \item{observed_col}{Colour of the observed trajectories.}
  \item{fitted_col}{Colour of the fitted trajectories.}
  \item{add_mean}{Logical. Add a black line showing the mean fitted
  trajectory across all samples, even when only a subset is displayed.}
  \item{...}{Reserved for additional arguments. Currently unused.}
}
\description{
Overlays the observed measurements and fitted mean curves on the
measurement grid used to fit the model.
}
\value{
A \code{ggplot} object that can be displayed or customized.
}
\seealso{\code{\link{plot_joint_fit}}, \code{\link{fit_mixfunmap}}}
\examples{
\dontrun{
fit <- fit_mixfunmap(pheno, index = time, Q = Q, K = K)
plot_fit(fit, samples = 1:5, fitted_col = "navy")
}
}
