\name{mean_gompertz}
\alias{mean_gompertz}
\title{Construct a Gompertz mean function}
\usage{
mean_gompertz()
}
\description{
Creates a Gompertz trajectory with asymptote \code{A}, growth rate
\code{K} and inflection time \code{T0}. Pass the result to \code{\link{fit_mixfunmap}} for a single environment
or include it in a candidate list for \code{\link{compare_mean_models}}.
}
\value{
A \code{mixfunmap_mean} object with three parameter names in
\code{par_names}. Its \code{mu} and \code{jac} functions evaluate the
mean and its Jacobian. The \code{init} and \code{clip} functions supply
starting values and enforce parameter bounds during fitting.
}
\seealso{\code{\link{gompertz_mu}}, \code{\link{gompertz_jac}},
  \code{\link{mean_logistic}}, \code{\link{mean_auto}}}
\examples{
model <- mean_gompertz()
model$par_names
model$mu(c(10, 0.8, 5), 1:9)
}
