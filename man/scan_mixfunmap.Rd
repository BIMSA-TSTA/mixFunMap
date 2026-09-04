\name{scan_mixfunmap}
\alias{scan_mixfunmap}
\alias{qkfunmap_scan}
\title{Scan markers with mixFunMap}
\usage{
scan_mixfunmap(
  fit,
  geno = NULL,
  test = c("wald", "p3d_lrt", "parameter_gxe"),
  snp_effect_parameters = NULL,
  snp_contrast = NULL,
  p3d = TRUE,
  genotype_levels = c(0, 1),
  genetic_model = c("binary", "additive"),
  gxe_statistics = "wald",
  primary_gxe = "wald",
  ...
)

qkfunmap_scan(
  fit_null,
  geno,
  pheno = NULL,
  t = NULL,
  Q = NULL,
  K = NULL,
  cores = 1,
  max_outer_snp = 6,
  tol_theta = 0.1,
  test = c("wald", "p3d_lrt"),
  include_intercept = NULL,
  damp_alpha = NULL,
  fix_tau3 = NULL,
  solver = NULL,
  snp_effect_parameters = NULL,
  snp_contrast = NULL
)
}
\arguments{
  \item{fit, fit_null}{A fitted mixFunMap SNP-free model.}
  \item{geno}{Marker-by-sample genotype matrix.}
  \item{test}{For a single-environment fit, \code{"wald"} or
  \code{"p3d_lrt"}. A joint fit supports only \code{"parameter_gxe"} and
  uses it by default.}
  \item{snp_effect_parameters}{\code{NULL} for every mean parameter or a
  unique vector selected from \code{fit$mean$par_names}.}
  \item{snp_contrast}{Optional full-row-rank numeric matrix with one column
  per active SNP-effect parameter. Linear contrasts are Wald-only.}
  \item{p3d}{Must be \code{TRUE}; marker scans reuse SNP-free variance
  estimates.}
  \item{genotype_levels}{Joint-scan endpoint coding \code{c(0, 1)}.}
  \item{genetic_model}{For a joint scan, exact binary calls or additive
  dosages in \eqn{[0,1]}.}
  \item{gxe_statistics, primary_gxe}{Retained for reproduction-script
  compatibility and both must be \code{"wald"}.}
  \item{pheno}{Time-by-sample phenotype matrix inherited from the fit when
  omitted.}
  \item{t}{Numeric measurement index inherited from the fit when omitted.}
  \item{Q}{Optional sample-by-covariate matrix.}
  \item{K}{Sample-by-sample kinship matrix.}
  \item{cores}{Number of PSOCK workers.}
  \item{max_outer_snp, tol_theta}{Marker-fit nonlinear controls.}
  \item{include_intercept}{Whether to include a fixed intercept.}
  \item{damp_alpha}{Nonlinear update damping factor.}
  \item{fix_tau3}{Optional legacy variance constraint used by reproduction
  code.}
  \item{solver}{Mixed-model solver inherited from the fit when omitted.}
  \item{...}{Additional arguments passed to the selected scan implementation.}
}
\description{
Scans markers using variance parameters estimated by the SNP-free Q+K model.
Single-environment tests can include all mean parameters, a selected parameter
subspace, or a general linear Wald contrast. The manuscript joint scan tests
the three logistic parameter differences between environments.
}
\value{
A \code{mixfunmap_scan}. Marker statistics are in \code{beta};
\code{test_spec} records the tested hypothesis and parameter order. Joint
results contain six environment-specific SNP coefficients, differences for
\code{A}, \code{K}, and \code{T0}, the three-degree-of-freedom Wald statistic,
validity diagnostics, multiple-testing corrections, and genomic inflation.
}
\details{
For example, \code{snp_effect_parameters = c("A", "K")} fits a reduced
alternative in which the marker has no \code{T0} coefficient. This does not
remove the population or kinship components for \code{T0}. A contrast matrix
tests linear combinations of the active marker coefficients without changing
their fitted parameterization.

The joint hypothesis is
\deqn{[-I_3, I_3]\beta = 0}
for the environment-specific \code{A}, \code{K}, and \code{T0} effects. It is
evaluated with a three-degree-of-freedom Wald test while retaining the
SNP-free joint variance estimates.
}
\examples{
\dontrun{
fit <- fit_mixfunmap(pheno, index, Q = Q, K = kinship,
                     mean = mean_logistic(), geno = geno)
scan <- scan_mixfunmap(fit, test = "wald")
scan_AK <- scan_mixfunmap(
  fit, test = "wald", snp_effect_parameters = c("A", "K")
)
}
}
