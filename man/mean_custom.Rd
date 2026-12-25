\name{mean_custom}
\alias{mean_custom}
\title{Construct a user-defined mean and Jacobian module}
\usage{
mean_custom(mu, jac, init, par_names, clip = NULL, name = "custom")
}
\arguments{
  \item{mu}{Function \code{mu(theta, index)} returning one finite numeric mean
  for every index value.}
  \item{jac}{Function \code{jac(theta, index)} returning a finite numeric
  matrix with \code{length(index)} rows and one column per parameter.}
  \item{init}{A finite numeric parameter vector or a function
  \code{init(pheno, index)} returning that vector.}
  \item{par_names}{Unique, non-empty, syntactically valid R parameter names.}
  \item{clip}{Optional function \code{clip(theta_mat, index)} that enforces
  constraints and returns a finite numeric matrix with unchanged dimensions.}
  \item{name}{A non-empty display name for the module.}
}
\description{
Creates a validated mean-function object accepted by \code{fit_mixfunmap()}.
The user supplies both the mean vector and its analytic Jacobian.
Include the resulting module in the candidate list for
\code{\link{compare_mean_models}} or \code{\link{mean_auto}}.
}
\details{
The parameter order in \code{mu}, \code{jac}, \code{init}, and \code{clip}
must match \code{par_names}. The contract is checked against the phenotype and
index when fitting starts. User-defined modules support single-environment
fitting, Wald and P3D scanning, parameter-subspace tests, linear Wald
contrasts, curve reconstruction, and diagnostic plotting. The current joint
two-environment model accepts only \code{mean_logistic()}.

Functions used on PSOCK workers must be serializable. A custom module named
\code{"gompertz"} remains custom and does not activate the built-in C++ path.
}
\value{
An object of class \code{mixfunmap_mean}.
}
\examples{
quadratic <- mean_custom(
  mu = function(theta, index) {
    theta[1] + theta[2] * index + theta[3] * index^2
  },
  jac = function(theta, index) {
    cbind(B0 = 1, B1 = index, B2 = index^2)
  },
  init = c(B0 = 0, B1 = 0, B2 = 0),
  par_names = c("B0", "B1", "B2"),
  name = "quadratic"
)
quadratic$mu(c(1, 2, 3), 0:2)
}
