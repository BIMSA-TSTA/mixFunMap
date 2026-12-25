\name{mixFunMap-package}
\alias{mixFunMap-package}
\alias{kinship_vanraden}
\alias{stabilize_kinship}
\alias{prepare_mixfunmap_inputs}
\alias{gompertz_mu}
\alias{gompertz_jac}
\alias{logistic_mu}
\alias{logistic_jac}
\alias{lop_basis}
\alias{mean_gompertz}
\alias{mean_logistic}
\alias{mean_lop}
\alias{sad1_base}
\alias{plot_fit}
\alias{plot_qq}
\alias{plot_manhattan}
\title{Mixed functional mapping for dynamic traits}
\description{
Fits mixed functional mapping models for longitudinal traits using logistic,
Gompertz, Legendre polynomial or user-defined mean functions.
}
\details{
Canonical inputs use index-by-sample phenotype matrices, marker-by-sample
genotype matrices, sample-by-covariate Q matrices, and sample-by-sample
kinship matrices. The recommended workflow is \code{fit_mixfunmap()},
\code{scan_mixfunmap()}, \code{estimate_genotype_curves()}, and
\code{estimate_genetic_sd()}. See \code{\link{fit_mixfunmap}} and
\code{\link{scan_mixfunmap}} for fitting and scanning options.

The standard Gompertz mean is
\deqn{A\exp\{-\exp[-K(t-T0)]\}.}
It uses the same \code{A}, \code{K}, and \code{T0} parameter names as the
logistic module. Use \code{\link{compare_mean_models}} to compare candidate
population mean curves by AIC or BIC before a single-environment scan.
Use \code{\link{mean_auto}} for selection after sample alignment.
}
\keyword{package}
