\name{estimate_genotype_curves}
\alias{estimate_genotype_curves}
\alias{estimate_genetic_sd}
\title{Estimate standardized genotype curves and dynamic genetic standard deviation}
\description{
Reconstructs counterfactual genotype trajectories for selected markers under a
common empirical Q+K background distribution, then optionally summarizes their
marker-specific dynamic genetic standard deviation.
}
\usage{
estimate_genotype_curves(
  scan,
  geno = NULL,
  snp = "top",
  hardcall = NULL,
  index = NULL,
  genotype_levels = NULL,
  background = c("refit", "null_centered"),
  max_outer_snp = 40L,
  tol_theta = 0.01,
  damp_alpha = NULL,
  verbose = FALSE,
  require_converged = TRUE,
  retain_individual = TRUE
)

estimate_genetic_sd(
  genotype_curves,
  method = c("conditional", "marginal", "both"),
  weights = c("observed", "equal")
)
}
\arguments{
  \item{scan}{A \code{mixfunmap_scan} object, or a saved result wrapper with
  the scan in its \code{scan} member.}
  \item{geno}{Marker-by-sample dosage matrix used for the mixFunMap scan.}
  \item{snp}{One or more marker names or indices, or \code{"top"}.}
  \item{hardcall}{Optional marker-by-sample hard-call matrix used for genotype
  classes, empirical frequencies, and observed group summaries. Missing calls
  are allowed.}
  \item{index}{Prediction index. Defaults to the fitted index.}
  \item{genotype_levels}{Optional numeric genotype levels. When omitted,
  observed integer hard-call classes are used for each marker.}
  \item{background}{\code{"refit"} performs a selected-marker fixed-variance
  refit under the original Q, K, residual, and random-effect variance settings.
  \code{"null_centered"} uses the faster centered-null approximation.}
  \item{max_outer_snp, tol_theta, damp_alpha, verbose}{Controls for the
  selected-marker refit only. They do not modify the saved scan or null fit.}
  \item{require_converged}{Require the selected-marker nonlinear refit to meet
  its outer convergence criterion. If \code{FALSE}, an unconverged refit emits
  a warning and its status is retained in \code{diagnostics}.}
  \item{retain_individual}{Retain every sample-background counterfactual curve.
  This is required for the conditional genetic-standard-deviation definition.}
  \item{genotype_curves}{An object returned by
  \code{estimate_genotype_curves()}.}
  \item{method}{\code{"conditional"} computes genotype variance within each
  fixed sample background, averages variance across backgrounds, then takes one
  square root. \code{"marginal"} computes the weighted standard deviation of
  the population-standardized genotype mean curves. \code{"both"} returns both.}
  \item{weights}{Use empirical observed genotype frequencies or equal weights
  across observed genotype classes.}
}
\value{
\code{estimate_genotype_curves()} returns a
\code{mixfunmap_genotype_curves} list with population curves, individual
counterfactual curves, frequencies, marker coefficients, and refit diagnostics.
\code{estimate_genetic_sd()} returns a \code{mixfunmap_genetic_sd} list whose
\code{curve} member contains the dynamic genetic variance and standard
deviation.
}
\details{
For sample background \eqn{i}, genotype dosage \eqn{g}, and marker \eqn{s},
the counterfactual trajectory is
\deqn{m_{isg}(t)=\mu(t;\theta_{i,bg,s}+g\beta_s).}
The conditional genetic variance is computed within every sample background
using the same genotype-frequency weights, averaged across samples, and square
rooted only after variance averaging. This isolates the marker-induced
separation from variation among the Q+K backgrounds. It is a descriptive effect
size; marker significance remains defined by the scan Wald or P3D-LRT test.
}
\examples{
\dontrun{
curves <- estimate_genotype_curves(
  scan, geno,
  snp = c("marker1", "marker2"),
  hardcall = geno_hardcall,
  background = "refit"
)
gsd <- estimate_genetic_sd(curves, method = "conditional")
}
}
