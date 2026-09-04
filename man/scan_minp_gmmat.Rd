\name{scan_minp_gmmat}
\alias{scan_minp_gmmat}
\title{Combine time-point GMMAT scans by Bonferroni minP}
\usage{
scan_minp_gmmat(
  pheno,
  geno,
  index,
  Q = NULL,
  K = NULL,
  marker_map = NULL,
  correction = "bonferroni",
  maxiter = 200L,
  tol = 1e-05,
  primary_optimizer = "AI",
  fallback_optimizer = "Brent",
  dispersion_boundary = 1e-10,
  verbose = FALSE,
  ncores = 1L,
  retain_marker = NULL
)
}
\arguments{
\item{pheno}{Numeric observation-index by sample phenotype matrix.}
\item{geno}{Numeric marker by sample dosage matrix.}
\item{index}{Numeric observation index.}
\item{Q}{Optional named sample by covariate matrix.}
\item{K}{Optional named sample kinship matrix.}
\item{marker_map}{Optional data frame containing \code{marker}, \code{chr}, and \code{pos}.}
\item{correction}{Currently only \code{"bonferroni"}.}
\item{maxiter, tol}{GMMAT optimizer controls.}
\item{primary_optimizer}{Primary GMMAT optimizer.}
\item{fallback_optimizer}{Optimizer used after primary failure.}
\item{dispersion_boundary}{Residual-dispersion boundary threshold.}
\item{verbose}{Whether GMMAT prints progress.}
\item{ncores}{Positive number of parallel observation-index workers. Each worker uses one core for \code{GMMAT::glmm.score()} because plain-text genotype input does not support multi-core scoring.}
\item{retain_marker}{Marker IDs for which per-index effects are retained.}
}
\value{
A marker-level data frame. Per-index p-values, statistics, effects, optimizer
audits, and timing are stored as attributes.
}
\description{
Fits a Gaussian GMMAT model at every observation index and returns
\code{min(1, T * min(p_t))} for each marker.
}
