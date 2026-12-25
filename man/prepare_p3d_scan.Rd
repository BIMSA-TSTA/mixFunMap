\name{prepare_p3d_scan}
\alias{prepare_p3d_scan}
\title{Prepare repeated full-parameter marker scans for one null fit}
\usage{
prepare_p3d_scan(fit, test = c("wald", "p3d_lrt"))
}
\arguments{
  \item{fit}{A usable single-environment null model returned by
    \code{\link{fit_mixfunmap}} or \code{\link{fit_fixed_tau_retry}}.}
  \item{test}{The marker test, fixed for the lifetime of this scanner.}
}
\description{
Prepares the full-parameter marker scan once for a fitted model with estimated
or supplied variances. For P3D likelihood ratios, refresh the null once and
keep the usual final refresh for every marker. Wald scans do not need the
likelihood refresh. The model's kinship factors are reusable across packets.
}
\value{
A function with arguments \code{geno}, \code{max_outer_snp = 6L} and
\code{tol_theta = 0.1}. Each call returns a single-process scan object like
\code{\link{scan_mixfunmap}}. Supply aligned markers by individuals. For
parallel use, send the function once to each initialized worker. All workers
must have the same package version. A new model requires a new scanner.
Calling the function again on a marker restarts its fit from the null.
Use identical marker blocks for bitwise reproducibility. The first Wald
solve can differ between a single marker and a batch.
The \code{null_refreshes} attribute counts null likelihood refreshes at
preparation. The prepared null omits any attached genotype matrix.
}
