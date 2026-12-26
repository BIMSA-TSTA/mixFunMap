\name{plot_manhattan}
\alias{plot_manhattan}
\title{Plot marker association signals by position}
\usage{
plot_manhattan(scan, map = NULL, statistic = c("primary", "wald", "lrt"),
               ...)
}
\arguments{
  \item{scan}{A result from \code{\link{scan_mixfunmap}} or a list
  containing a \code{beta} table with the selected p-value column.}
  \item{map}{Optional marker table in the row order of \code{scan$beta}.
  A numeric \code{pos}, \code{position} or \code{bp} column sets the
  horizontal coordinates. A \code{chr}, \code{chrom} or \code{chromosome}
  column assigns colours by chromosome.}
  \item{statistic}{Select \code{pval} for \code{"primary"},
  \code{wald_pval} for \code{"wald"} or \code{lrt_pval} for
  \code{"lrt"}. The selected column must be present.}
  \item{...}{Reserved for additional arguments. Currently unused.}
}
\description{
Plots the negative base-10 logarithm of each marker p-value against
the supplied positions or, by default, the marker order in the scan.
}
\details{
The function matches rows by position in the table. Supply at least
one row per marker in the scan. A shorter map is ignored. Positions are
used directly, so supply cumulative positions for a continuous axis
across chromosomes.
}
\value{
A \code{ggplot} object with one point per marker having plottable values.
}
\seealso{\code{\link{plot_qq}}, \code{\link{scan_mixfunmap}}}
\examples{
scan <- list(beta = data.frame(pval = c(0.002, 0.23, 0.51, 0.87)))
map <- data.frame(chr = c(1, 1, 2, 2), pos = c(15, 30, 60, 95))
plot_manhattan(scan, map = map)
}
