\name{compare_residual_models}
\alias{compare_residual_models}
\alias{compare_residual_models_joint}
\alias{residual_auto}
\alias{residual_custom}
\alias{residual_iid}
\alias{residual_cs}
\alias{residual_ar1}
\alias{residual_sad1}
\alias{print.mixfunmap_residual_comparison}
\title{Screen specified time covariance structures before a marker scan}
\description{
Compare residual covariance structures on one common SNP-free Q+K model.
The comparison reuses a kinship eigendecomposition and a single mean design
across the requested candidates. The default criterion is BIC.
}
\usage{
compare_residual_models(pheno, index, Q = NULL, K, mean = mean_logistic(),
  candidates, criterion = c("BIC", "AIC"), include_intercept = TRUE,
  tau2_lower = 1e-6, tau2_upper = 50)

compare_residual_models_joint(pheno_env1, pheno_env2, index, Q = NULL, K,
  candidates, criterion = c("BIC", "AIC"),
  cov_model = c("correlated", "independent"), include_intercept = TRUE)

residual_auto(candidates, criterion = c("BIC", "AIC"))

residual_iid()
residual_cs()
residual_ar1()
residual_sad1(fixed_one = FALSE)
residual_custom(name, fun, start, lower, upper)

\method{print}{mixfunmap_residual_comparison}(x, ...)
}
\arguments{
  \item{pheno, pheno_env1, pheno_env2}{Complete numeric time-by-sample
  matrices with sample IDs in column names. The joint analysis uses two
  logistic curves measured on the same time grid.}
  \item{index}{Strictly increasing numeric measurement times.}
  \item{Q, K}{Optional sample-by-covariate matrix and required kinship matrix,
  both with sample IDs. Inputs are aligned before scoring.}
  \item{mean}{A fixed or automatically selected mean trajectory. The mean
  family and order are resolved once before covariance screening.}
  \item{candidates}{A character vector or list of names and residual modules.
  Allowed names are \code{"iid"}, \code{"cs"}, \code{"ar1"} and \code{"sad1"}.
  Paired data also allow \code{"sad1_fixed_one"}.
  Only the specified candidates are compared. Optional list names label rows.}
  \item{criterion}{Information criterion to minimize. Both scores are returned.}
  \item{include_intercept}{Include an intercept in the subject design.}
  \item{tau2_lower, tau2_upper}{Positive lower and upper bounds for the
  diagonal genetic variances, in curve parameter order.}
  \item{cov_model}{Estimate the between-environment residual correlation
  or set it to zero. This choice is held fixed across temporal structures.}
  \item{fixed_one}{For joint analyses, fix SAD(1) phi at one.}
  \item{name}{Distinct label for a user-defined structure.}
  \item{fun}{Function of \code{(par, time)} returning the full finite
  symmetric positive definite numeric covariance matrix in visit order.
  Include the variance scale in this function.}
  \item{start, lower, upper}{Equal-length finite parameter vectors in the
  natural coordinates used by \code{fun}. Give one entry per free parameter
  in the same order, with a feasible start and strictly ordered bounds.
  Names on \code{start} are passed to the function.}
  \item{x}{A residual model comparison.}
  \item{...}{Additional arguments for printing the table.}
}
\details{
IID estimates a common variance. CS estimates a variance and an exchangeable
correlation greater than \eqn{-1/(T-1)} for \eqn{T} visits. AR(1) uses
\eqn{\rho^{|i-j|}} for visits \eqn{i} and \eqn{j} and can have negative
lag-one correlation. Consecutive visits have correlation \eqn{\rho}
even when the observation times are unevenly spaced.
SAD(1) uses \code{sad1_base} times the innovation
variance, starting with one innovation at the first visit. Single-environment
phi is in [0.0001, 0.98]. Joint phi can be estimated up to 0.999 or fixed at 1.

The joint covariance is a two-by-two environmental covariance times a common
temporal factor in Kronecker product order, with all observations from
environment one first. The custom matrix gives the covariance of environment
one. A relative standard deviation scales it for environment two. Each
candidate retains the same diagonal genetic covariance structure.

The working design uses a common basis or a common Jacobian evaluated at
the population curve. Subjects must outnumber the full-rank columns in
the subject design and visits must outnumber curve parameters. The reduced
likelihood is exact for the linear Legendre design. Nonlinear rankings
approximate the model at the common linearization. Each candidate estimates
its own free covariance parameters by REML. Write \eqn{d} for their number
including the diagonal genetic variances and \eqn{n} for the retained subject
count. Scores are \eqn{-2\ell_R+2d} and \eqn{-2\ell_R+\log(n)d}.
The subject count is a BIC convention for related samples. Compare scores
only within the same screen. They have a different likelihood and observation
unit from \code{compare_mean_models}.

Failed candidates have no score. Rows within 0.0001 of the best score are
treated as numerical ties, resolved in input order. Boundary solutions
remain eligible and are flagged for review before a full fit. The full
fit re-estimates the selected covariance under its fitting controls.
}
\value{
The constructors return modules for the \code{residual} argument of
\code{\link{fit_mixfunmap}} or \code{\link{fit_mixfunmap_joint}}.
The comparison functions return a \code{mixfunmap_residual_comparison}
with \code{table}, \code{best_residual}, \code{parameters}, \code{tau2},
\code{criterion}, \code{approximate}, the population reference and alignment
information. The table includes degrees of freedom, working log likelihood,
AIC, BIC, selection, convergence and boundary diagnostics. The print method
returns its input invisibly.
}
\examples{
set.seed(16)
t <- c(0, 1, 3, 4, 8, 10)
y <- matrix(rnorm(6 * 20), nrow = 6)
K <- diag(ncol(y))
rownames(K) <- colnames(K) <- colnames(y) <- paste0("s", seq_len(ncol(y)))
kernel <- residual_custom("Gaussian", function(par, time) {
  d <- outer(time, time, "-")
  par["variance"] * exp(-par["rate"] * d^2) + diag(par["nugget"], length(time))
}, start = c(variance = 1, rate = 0.1, nugget = 0.01),
   lower = c(1e-8, 1e-8, 1e-8), upper = c(100, 100, 100))
cmp <- compare_residual_models(y, t, K = K, mean = mean_lop(1),
                               candidates = list("iid", "sad1", kernel))
print(cmp)
cmp$best_residual$name
}
\seealso{\code{\link{compare_mean_models}}, \code{\link{scan_mixfunmap}}}
