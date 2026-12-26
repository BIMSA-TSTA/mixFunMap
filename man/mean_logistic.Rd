\name{mean_logistic}
\alias{mean_logistic}
\title{Construct a logistic mean function}
\usage{
mean_logistic()
}
\description{
Creates a logistic trajectory with asymptote \code{A}, growth rate
\code{K} and inflection time \code{T0}. This is the default for \code{\link{fit_mixfunmap}} and the mean
function supported by \code{\link{fit_mixfunmap_joint}}.
}
\value{
A \code{mixfunmap_mean} object with three parameter names in
\code{par_names}. Its \code{mu} and \code{jac} functions evaluate the
mean and its Jacobian. The \code{init} and \code{clip} functions supply
starting values and enforce parameter bounds during fitting.
}
\seealso{\code{\link{logistic_mu}}, \code{\link{logistic_jac}},
  \code{\link{mean_gompertz}}, \code{\link{mean_auto}}}
\examples{
model <- mean_logistic()
model$par_names
model$mu(c(10, 0.8, 5), 1:9)
}
