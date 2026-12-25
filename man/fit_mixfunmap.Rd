\name{fit_mixfunmap}
\alias{fit_mixfunmap}
\alias{qkfunmap_null}
\title{Fit a single-environment Q+K trajectory model}
\usage{
fit_mixfunmap(
  pheno, index, Q = NULL, K, mean = mean_logistic(),
  engine = c("auto", "henderson", "dense", "cpp_dense", "R_dense"),
  geno = NULL, fix_tau3 = FALSE, ...,
  optimization = c("auto", "legacy"), residual = NULL
)

qkfunmap_null(
  pheno, t, Q = NULL, K, include_intercept = TRUE, max_outer = 20,
  verbose = TRUE, damp_alpha = 0.2, fix_tau3 = FALSE, fast = FALSE,
  var_method = c("reml", "fast_reml", "fixed"), var_init = NULL,
  max_reml_optim = NULL, reml_every = NULL, reml_stop_after = NULL,
  solver = c("henderson", "cpp_dense", "R_dense"), reml_engine = NULL,
  mean = mean_logistic(), resid_cov = NULL, random_cov = NULL, ...,
  optimization = c("auto", "legacy")
)
}
\arguments{
  \item{pheno}{Numeric measurement-by-sample phenotype matrix.}
  \item{index, t}{Numeric measurement times, one per phenotype row.}
  \item{Q}{Optional sample-by-covariate fixed-effect matrix.}
  \item{K}{Sample-by-sample kinship matrix.}
  \item{mean}{A built-in or custom trajectory module, the \code{best_mean}
  from \code{\link{compare_mean_models}}, or \code{\link{mean_auto}()} to
  select once after sample alignment. The default remains logistic.}
  \item{engine}{High-level solver choice. The default uses Henderson equations.}
  \item{geno}{Optional marker-by-sample matrix retained for scanning.}
  \item{fix_tau3}{Whether to constrain the third random-effect variance.}
  \item{include_intercept}{Whether to include a fixed intercept.}
  \item{max_outer, damp_alpha}{Outer iteration limit and update damping.}
  \item{verbose}{Whether to report fit progress.}
  \item{fast}{Use the shorter REML schedule with the default variance method.}
  \item{var_method}{Estimate variances by REML, use a shorter REML schedule
  or keep the starting values fixed.}
  \item{var_init}{Optional list of starting variance parameters.}
  \item{max_reml_optim, reml_every, reml_stop_after}{REML iteration limit,
  update interval and final outer iteration for updates.}
  \item{solver, reml_engine}{Internal coefficient solver and REML engine.}
  \item{resid_cov, random_cov}{Optional internal covariance specifications.}
  \item{residual}{Pass by name. A residual name, a module such as
  \code{\link{residual_ar1}()}, a comparison's \code{best_residual}, or
  \code{\link{residual_auto}()} for screening after sample alignment.
  The default retains SAD(1). Automatic selection requires free diagonal
  genetic variances and the full fixed-effect design.}
  \item{...}{Additional named fitting controls. Pass
  \code{kinship_cov = "unstructured"} (alias \code{"full"}) to estimate
  all covariances of the growth parameters. Default \code{"diagonal"}.}
  \item{optimization}{Pass by name. The default \code{"auto"} reuses
  Henderson calculations and enables optimized built-in mean evaluation
  where available. Use \code{"legacy"} for the reference computation.
  Both modes follow the requested variance-estimation schedule.}
}
\description{
Fits the SNP-free model once for subsequent P3D scans. The public function
aligns samples by ID before calling the internal \code{qkfunmap_null()}.
}
\details{
For p curve parameters the genetic random effects have covariance
\eqn{K \otimes G}. The unstructured model estimates p marginal variances
and p(p-1)/2 partial correlations, ordered by lower-triangular rows.
The correlation Cholesky factor has unit-length rows. Each partial
correlation is bounded in absolute value by 0.999 for numerical stability.
The null estimate is held fixed for the marker scan and selected-marker refits.
Choose the residual family explicitly when fitting the unstructured model.
The residual screen assumes diagonal genetic variances.

When using the default Henderson implementation, a repeated call for a
nonconverged built-in model with increased iteration limits can reuse
a contiguous sequence of successful iterations. Inputs, model settings,
stopping criteria and the REML schedule must match. A call never increases
the user's limits. Use \code{options(mixFunMap.reuse = FALSE)} to bypass
reuse across calls. A fresh objective cache is used per linearization.
For at least 80 samples an optional \code{mixFunMap.reml_workers} R option
sets the worker budget for finite differences. The default is serial.
A local worker pool specified by \code{mixFunMap.reml_cluster} takes
precedence and remains under the caller's control.
}
\value{
A \code{mixfunmap_fit} with aligned inputs, the resolved mean, trajectory
estimates, variance components, diagnostics and \code{optimization}.
For a usable unstructured fit inspect \code{genetic_covariance},
\code{genetic_correlation} and \code{genetic_diagnostics}.
\code{random_rho} contains partial correlations, not pairwise correlations.
The internal fitter returns a \code{mixfunmap_null} without the alignment audit.
For automatic cross-family selection, \code{fit$mean$model_selection}
records the comparison table and \code{fit$mean$selected_by} the criterion.
Inspect \code{fit$residual_name}, \code{fit$residual_parameters} and, for
automatic screening, \code{fit$residual_selection}. The legacy fields
\code{phi} and \code{gamma} are specific to SAD(1).
}
\seealso{\code{\link{scan_mixfunmap}}, \code{\link{fit_mixfunmap_joint}}}
