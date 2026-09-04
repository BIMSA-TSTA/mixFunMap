\name{scan_ordinary_funmap}
\alias{scan_ordinary_funmap}
\title{Scan markers with ordinary FunMap}
\usage{
scan_ordinary_funmap(
  pheno,
  geno,
  index,
  marker_map = NULL,
  min_group_n = 5L,
  maxit = 300L,
  reltol = 1e-08,
  retain_marker = NULL,
  null_fit = NULL,
  genetic_model = c("genotypic", "additive"),
  genotype_levels = c(0, 1, 2),
  missing_genotype = c("error", "omit"),
  sparse_group = c("fail", "omit")
)
}
\arguments{
\item{pheno}{Numeric observation-index by sample phenotype matrix.}
\item{geno}{Numeric marker by sample genotype matrix.}
\item{index}{Numeric observation index.}
\item{marker_map}{Optional data frame containing \code{marker}, \code{chr}, and \code{pos}.}
\item{min_group_n}{Minimum retained sample count in a genotype group.}
\item{maxit}{Maximum number of BFGS iterations.}
\item{reltol}{Relative optimization tolerance.}
\item{retain_marker}{Marker IDs for which fitted curves should be retained.}
\item{null_fit}{Optional result from \code{fit_ordinary_funmap()}.}
\item{genetic_model}{Independent genotype curves or a dosage-additive parameter model.}
\item{genotype_levels}{Permitted genotype classes for the genotypic model.}
\item{missing_genotype}{Whether missing calls cause an error or are omitted marker-wise.}
\item{sparse_group}{Whether sparse groups invalidate a marker or are omitted.}
}
\value{
A marker-level data frame containing primary LRT and auxiliary Wald results.
Null-fit, timing, and retained-curve information are stored as attributes.
}
\description{
Fits logistic curves by genotype class under a fixed SAD(1) covariance. Two
retained groups use three degrees of freedom; three retained groups use six.
}
