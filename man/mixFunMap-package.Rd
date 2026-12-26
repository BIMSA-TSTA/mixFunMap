\name{mixFunMap-package}
\alias{mixFunMap-package}
\title{Mixed functional mapping for dynamic traits}
\description{
Fits mixed functional mapping models for longitudinal traits using logistic,
Gompertz, Legendre polynomial or user-defined mean functions.
}
\details{
Canonical inputs use index-by-sample phenotype matrices, marker-by-sample
genotype matrices, sample-by-covariate Q matrices, and sample-by-sample
kinship matrices. Use \code{\link{kinship_vanraden}} to compute kinship
from marker dosages and \code{\link{prepare_mixfunmap_inputs}} to align
samples. Fit the null model with \code{\link{fit_mixfunmap}}, then scan
markers with \code{\link{scan_mixfunmap}}. For selected markers, use
\code{\link{estimate_genotype_curves}} and \code{\link{estimate_genetic_sd}}
to examine effects over time.

The standard Gompertz mean is
\deqn{A\exp\{-\exp[-K(t-T0)]\}.}
It uses the same \code{A}, \code{K}, and \code{T0} parameter names as the
logistic module. Use \code{\link{compare_mean_models}} to compare candidate
population mean curves by AIC or BIC before a single-environment scan.
Use \code{\link{mean_auto}} for selection after sample alignment.
}
\seealso{
\code{\link{mean_logistic}}, \code{\link{mean_gompertz}},
\code{\link{mean_lop}}, \code{\link{mean_custom}},
\code{\link{plot_fit}}, \code{\link{plot_qq}}, \code{\link{plot_manhattan}}
}
\keyword{package}
