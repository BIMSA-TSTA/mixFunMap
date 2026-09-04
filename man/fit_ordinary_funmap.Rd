\name{fit_ordinary_funmap}
\alias{fit_ordinary_funmap}
\title{Fit the ordinary FunMap null model}
\usage{
fit_ordinary_funmap(pheno, index, maxit = 300L, reltol = 1e-08)
}
\arguments{
\item{pheno}{Numeric observation-index by sample phenotype matrix.}
\item{index}{Numeric observation index.}
\item{maxit}{Maximum number of BFGS iterations.}
\item{reltol}{Relative optimization tolerance.}
}
\value{An object of class \code{ordinary_funmap_fit}.}
\description{
Fits one population logistic trajectory and a SAD(1) residual covariance for
reuse by \code{scan_ordinary_funmap()}.
}
