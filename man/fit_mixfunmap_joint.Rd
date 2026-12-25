\name{fit_mixfunmap_joint}
\alias{fit_mixfunmap_joint}
\alias{plot_joint_fit}
\title{Fit the manuscript joint two-environment logistic model}
\usage{
fit_mixfunmap_joint(
  pheno_env1,
  pheno_env2,
  index,
  Q = NULL,
  K,
  geno = NULL,
  mean = mean_logistic(),
  cov_model = c("correlated", "independent"),
  kinship_cov = "diagonal",
  start = "separate_fits",
  phi_mode = c("estimated", "fixed_one"),
  engine = c("auto", "henderson"),
  include_intercept = TRUE,
  max_outer = 30,
  max_reml_optim = 100,
  tol_theta = 1e-4,
  tol_ml = 1e-7,
  damp_alpha = 0.2,
  verbose = TRUE,
  tol_curve = tol_theta,
  ...,
  optimization = c("auto", "legacy"),
  residual = NULL
)

plot_joint_fit(
  fit,
  samples = NULL,
  observed_col = "grey70",
  fitted_col = "#1f77b4",
  ...
)
}
\arguments{
  \item{pheno_env1, pheno_env2}{Matched time-by-sample phenotype matrices.}
  \item{index}{Common numeric measurement-time vector.}
  \item{Q}{Optional sample-by-covariate fixed-effect matrix.}
  \item{K}{Sample-by-sample kinship matrix.}
  \item{geno}{Optional marker-by-sample genotype matrix retained for scanning.}
  \item{mean}{The built-in \code{mean_logistic()} module.}
  \item{cov_model}{\code{"correlated"} estimates a cross-environment
  residual correlation. \code{"independent"} fixes it to zero. The time
  structure is shared, with environment-specific scales.}
  \item{residual}{Pass by name. A time covariance name or module, the
  \code{best_residual} from \code{\link{compare_residual_models_joint}},
  or \code{\link{residual_auto}()}. Default SAD(1). For automatic screening,
  omit \code{phi_mode} and specify \code{"sad1_fixed_one"} to include
  the fixed-phi candidate.}
  \item{kinship_cov}{Use \code{"diagonal"} (the default) or
  \code{"unstructured"} (alias \code{"full"}). The latter estimates a
  single six-by-six genetic covariance including all cross-environment
  pairs, conditional on the specified residual model. The separate
  initialization fits use diagonal genetic covariance in either case.}
  \item{start}{Must be \code{"separate_fits"}.}
  \item{phi_mode}{Estimate shared phi or set \code{phi = 1} as in the rice
  analysis.}
  \item{engine}{Joint fitting uses the Henderson mixed-model equations.}
  \item{include_intercept}{Whether to add an intercept to Q.}
  \item{max_outer, max_reml_optim, tol_theta, tol_ml, damp_alpha, tol_curve}{
  Nonlinear and REML controls.}
  \item{verbose}{Whether to report fitting progress.}
  \item{fit}{A joint model fit.}
  \item{samples}{Sample indices to display.}
  \item{observed_col, fitted_col}{Plot colours.}
  \item{...}{Additional lower-level fit or plotting arguments. For an
  unstructured joint SAD(1) fit only, a non-negative
  \code{genetic_logdet_penalty} subtracts that multiple of the log determinant
  of the genetic correlation matrix from the negative working REML criterion.
  The default is zero. A positive value is an explicitly penalized sensitivity
  analysis, recorded in the fit. It is not ordinary REML and does not disable
  boundary checks.}
  \item{optimization}{Pass by name. The default \code{"auto"} reuses
  Henderson calculations during the separate and joint fits.
  Use \code{"legacy"} for the reference path. Scans inherit this choice
  unless explicitly overridden.}
}
\description{
Fits paired phenotypes with separate environment-specific logistic parameters
in one stacked Q+K likelihood. The two single-environment fits are used only
for initialization.
}
\value{
\code{fit_mixfunmap_joint()} returns a \code{mixfunmap_joint_fit} containing
six-parameter sample estimates, shared P3D variance parameters, original
phenotypes, initialization fits, the computation mode and an alignment audit.
For an unstructured fit \code{genetic_covariance} and
\code{genetic_correlation} are labelled in environment-major order.
See \code{\link{fit_mixfunmap}} for the partial correlation convention.
Setting the environment variable \code{MIXFUNMAP_EIGEN_JOINT} to 1 before
starting the workers uses single-threaded Eigen Cholesky for large
six-parameter Henderson systems in optimized mode. The default uses LAPACK.
The result also reports \code{residual_name}, \code{residual_parameters}
and the automatic comparison, if requested, in \code{residual_selection}.
\code{plot_joint_fit()} returns a \code{ggplot} object.
}
\examples{
\dontrun{
fit <- fit_mixfunmap_joint(
  y_control, y_stress, time, Q = Q, K = kinship, geno = geno / 2,
  cov_model = "correlated", kinship_cov = "diagonal", phi_mode = "fixed_one"
)
gxe <- scan_mixfunmap(
  fit, test = "parameter_gxe", genetic_model = "additive",
  gxe_statistics = "wald", primary_gxe = "wald"
)
plot_joint_fit(fit)
}
}
