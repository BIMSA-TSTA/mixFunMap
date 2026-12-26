\name{plot_qq}
\alias{plot_qq}
\title{Compare observed and expected marker p-values}
\usage{
plot_qq(scan, require_converged = FALSE,
        statistic = c("primary", "wald", "lrt"), ...)
}
\arguments{
  \item{scan}{A result from \code{\link{scan_mixfunmap}} or a list
  containing a \code{beta} table with the selected p-value column.}
  \item{require_converged}{Logical. If \code{TRUE}, restrict markers
  to the selected statistic's validity flag (\code{valid},
  \code{wald_valid} or \code{lrt_valid}) when available. If this flag
  is absent, use \code{converged} when present.}
  \item{statistic}{Select \code{pval} for \code{"primary"},
  \code{wald_pval} for \code{"wald"} or \code{lrt_pval} for
  \code{"lrt"}. The selected column must be present.}
  \item{...}{Reserved for additional arguments. Currently unused.}
}
\description{
Plots ordered marker p-values against uniform quantiles from
\code{stats::ppoints} on the negative base-10 logarithmic scale.
Only finite p-values in \eqn{(0,1]} are used. The dashed diagonal
marks equality of expected and observed values.
}
\value{
A \code{ggplot} object. The function signals an error if there are
no valid p-values to display.
}
\seealso{\code{\link{plot_manhattan}}, \code{\link{scan_mixfunmap}}}
\examples{
scan <- list(beta = data.frame(pval = c(0.002, 0.23, 0.51, 0.87),
                               valid = c(1, 1, 1, 0)))
plot_qq(scan, require_converged = TRUE)
}
