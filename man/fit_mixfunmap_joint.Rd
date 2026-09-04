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
  ...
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
  residual correlation; \code{"independent"} fixes it to zero. Both use a
  shared SAD phi and environment-specific gamma scales.}
  \item{kinship_cov}{Must be \code{"diagonal"}, giving six independent
  parameter-level kinship random effects.}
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
  \item{...}{Additional lower-level fit or plotting arguments.}
}
\description{
Fits paired phenotypes with separate environment-specific logistic parameters
in one stacked Q+K likelihood. The two single-environment fits are used only
for initialization.
}
\value{
\code{fit_mixfunmap_joint()} returns a \code{mixfunmap_joint_fit} containing
six-parameter sample estimates, shared P3D variance parameters, original
phenotypes, initialization fits, and an alignment audit.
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
