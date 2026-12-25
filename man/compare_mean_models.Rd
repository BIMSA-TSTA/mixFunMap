\name{compare_mean_models}
\alias{compare_mean_models}
\alias{mean_auto}
\alias{plot_mean_comparison}
\alias{print.mixfunmap_mean_comparison}
\title{Compare population mean trajectories before a single-environment scan}
\description{
Fit candidate curves to the same time-specific population means and select
the smallest AIC or BIC. Inspect the comparison before proceeding, or supply
\code{mean_auto()} to \code{\link{fit_mixfunmap}} to select after alignment.
}
\usage{
compare_mean_models(pheno, index, candidates, criterion = c("BIC", "AIC"),
                    degree_candidates = NULL)

mean_auto(candidates, criterion = c("BIC", "AIC"), degree_candidates = NULL)

plot_mean_comparison(comparison)

\method{print}{mixfunmap_mean_comparison}(x, ...)
}
\arguments{
  \item{pheno}{Numeric time-by-sample phenotype matrix. The standalone
  comparison takes the mean of observed values at each time. Each row
  needs at least one observation. Mixed-model fitting requires complete
  inputs. Use the same samples for screening and fitting.}
  \item{index}{Finite, strictly increasing times, one per row of \code{pheno}.}
  \item{candidates}{Required. Specify a vector of built-in names or a list
  mixing names and optionally named mean modules. \code{"sigmoid"} compares
  just \code{"logistic"} and \code{"gompertz"}. \code{"lop"} or
  \code{"legendre"} compares only polynomial orders. Names are case
  insensitive. Use \code{\link{mean_custom}} for a user-defined curve.
  Each \code{mean_lop("auto")} expands to one candidate per distinct
  \code{degree_candidates} value (default 1 through 6). To compare a fixed
  order, supply e.g. \code{mean_lop(4)}. The comparison criterion applies to
  all candidates. Duplicate labels are made unique.}
  \item{criterion}{Information criterion to minimize. The default is BIC.}
  \item{degree_candidates}{Optional non-negative integer degrees for the
  \code{"lop"} or \code{"legendre"} name. The default is 1 through 6.
  For an explicit \code{mean_lop()} module, set the degrees inside that
  constructor instead.}
  \item{comparison, x}{A result returned by \code{compare_mean_models()}.}
  \item{...}{Further arguments passed to the data-frame print method.}
}
\details{
Specify the candidate set from the trait and observation design before
examining marker results. Only the requested candidates are scored.
This is a population curve screen using one equally weighted observation
per visit. It does not use markers, covariates, kinship, or a residual
time-correlation model. For \eqn{T} visits and \eqn{p} mean parameters the
working Gaussian model has \eqn{d=p+1} parameters including the common
residual variance. Given the residual sum of squares \eqn{RSS}, the scores are
\deqn{\ell = -T [\log(2\pi) + 1 + \log(RSS/T)]/2,}
\deqn{AIC=-2\ell+2d,\qquad BIC=-2\ell+d\log(T).}
For numerically exact fits the value of \eqn{RSS/T} used in scoring is
floored at machine epsilon times the squared maximum absolute observed
mean (scale one for all-zero means). Exact ties follow candidate order.
The legacy degree-only selector in \code{mean_lop("auto")} omits the
common variance penalty. This adds the same constant to all scores here
for ordinary fits and preserves the degree ranking.

Legendre coefficients are estimated by least squares. Logistic and Gompertz
curves use multiple starts and bounded optimization. The \code{at_boundary}
and \code{t0_outside} flags refer to built-in sigmoid parameter bounds and
inflection times outside the observed interval, respectively. Inspect these
flags before interpreting parameters. Custom curves use their own initial
values and clipping function with a numerical BFGS fit. Check starting values
when local minima are possible.

A candidate needs more visits than mean parameters and a full-rank final
Jacobian. Unusable fits remain in the table with missing scores and a reason.
An error is raised if no candidate can be scored. The selected mean module
is fitted anew with Q+K before scanning. The comparison scores describe the
working population mean model only. The two-environment interface continues
to require the built-in logistic mean.
}
\value{
\code{compare_mean_models()} returns a \code{mixfunmap_mean_comparison} with
\code{best_mean} (a resolved mean module), \code{criterion}, \code{table},
a named list of \code{coefficients}, a time-by-candidate matrix \code{fitted},
\code{index}, \code{observed} means and \code{n_observed} per visit.
The table contains candidate labels, Legendre degrees, curve parameter
counts (\code{npar}), total counts (\code{df}), convergence and diagnostics,
RMSE, R-squared, log likelihood, AIC, BIC, the difference from the best
score (\code{delta}) and a \code{selected} flag.

\code{mean_auto()} returns a deferred selection specification.
\code{plot_mean_comparison()} returns a ggplot with observed means and
fitted values for each successful candidate in criterion order.
Printing returns the comparison invisibly.
}
\examples{
time <- seq(0, 10, length.out = 20)
y <- logistic_mu(c(2, 1.1, 5), time) + 0.01 * cos(3 * time)
Y <- cbind(y - 0.05, y, y + 0.05)
growth <- compare_mean_models(Y, time, candidates = "sigmoid")
orders <- compare_mean_models(Y, time, candidates = "lop", degree_candidates = 2:6)
line <- mean_custom(
  mu = function(theta, index) theta[1] + theta[2] * index,
  jac = function(theta, index) cbind(1, index),
  init = c(0, 0), par_names = c("B0", "B1"), name = "linear"
)
models <- list(mean_logistic(), mean_gompertz(),
               mean_lop(degree_candidates = 2:4), line)
choice <- compare_mean_models(Y, time, models, criterion = "BIC")
print(choice)
choice$best_mean$name
plot_mean_comparison(choice)
spec <- mean_auto(models, criterion = "AIC")
}
\seealso{\code{\link{mean_custom}}, \code{\link{fit_mixfunmap}}}
