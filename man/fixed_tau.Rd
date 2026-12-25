\name{fit_fixed_tau_retry}
\alias{fit_fixed_tau_retry}
\title{Fit a logistic null model with prespecified kinship variances}
\usage{
fit_fixed_tau_retry(s, cfg, verbose = FALSE)
}
\arguments{
  \item{s}{List with a numeric \code{pheno} matrix (time points by
  individuals), its observation times \code{index}, a kinship matrix
  \code{K}, optional covariates \code{Q}, and \code{tau2}, a vector of
  three fixed nonnegative variances in the order A, k, t0. Align the rows
  of \code{Q} and both axes of \code{K} with the columns of \code{pheno}.
  The simulation input format is also supported, as described below.}
  \item{cfg}{A list of numerical controls or a list containing them in
  \code{mixfunmap}. Supply positive integer \code{max_outer},
  \code{max_resid_optim}, \code{retry_max_outer}, \code{retry_max_resid_optim},
  convergence tolerance \code{tol_theta}, damping factor \code{damp_alpha},
  \code{solver} (normally \code{"henderson"}) and optionally
  \code{reml_engine}.}
  \item{verbose}{Print progress for each computed outer iteration.}
}
\description{
Fit a logistic null model with fixed kinship variance components and estimate
the SAD(1) residual parameters by restricted maximum likelihood.
}
\details{
An unusable or unconverged first fit triggers a retry. If the inner iteration
limit does not decrease, the retry can reuse consecutive initial Henderson
iterations with successful optimization and coefficient solves. It recomputes
from the first uncertain iteration. The residual REML calculation reuses a
successful kinship factorization only within the current call and only with
an identical stabilized matrix.

For compatibility with simulation scripts, when \code{s$tau2} is absent
the function reads \code{s$truth$tau2_fit}. In this format the logical
switches \code{s$truth$has_Q} and \code{s$truth$has_K} select the
covariates and kinship. With kinship disabled it uses the identity matrix
and the caller's prespecified variances.
}
\value{
A \code{mixfunmap_fit} object suitable for \code{\link{qkfunmap_scan}}.
The \code{fixed_tau_diagnostics} attribute records whether a retry was
needed (\code{retried}), the number of initial iterations reused in it
(\code{reused_outer}), and the total number of outer iterations computed
across attempts (\code{computed_outer}). Check \code{converged} separately.
A final unusable fit raises an error.
}
