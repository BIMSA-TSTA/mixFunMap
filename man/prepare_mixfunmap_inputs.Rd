\name{prepare_mixfunmap_inputs}
\alias{prepare_mixfunmap_inputs}
\title{Align phenotype, genotype, covariate and kinship matrices by sample ID}
\usage{
prepare_mixfunmap_inputs(pheno, geno, Q = NULL, K, index, min_samples = 3L)
}
\arguments{
  \item{pheno}{Numeric measurement-by-sample matrix with sample IDs in
  the column names.}
  \item{geno}{Numeric marker-by-sample matrix with marker IDs in the row
  names and sample IDs in the column names. Supply \code{NULL} to omit it.}
  \item{Q}{Optional numeric sample-by-covariate matrix with sample IDs
  in the row names.}
  \item{K}{Symmetric numeric kinship matrix with the same set of sample
  IDs on both axes. Supply \code{NULL} to omit it during alignment.}
  \item{index}{Finite, strictly increasing measurement times, one per
  row of \code{pheno}.}
  \item{min_samples}{Minimum number of samples required in the intersection
  of all supplied matrices.}
}
\description{
Validates identifiers and dimensions, keeps samples shared by all inputs
and reorders the matrices to match the phenotype columns.
}
\details{
Each set of IDs must be unique and nonempty. Supply finite values in all
matrices. Validation precedes sample selection, so impute or filter missing
values before alignment. The function aligns both axes of \code{K} and
checks symmetry after matching its row and column IDs.
}
\value{
A \code{mixfunmap_inputs} list containing the aligned \code{pheno},
\code{geno}, \code{Q} and \code{K}, the measurement \code{index} and
the ordered \code{sample_ids}. The \code{phenotypes} list also holds
\code{pheno}. The \code{sample_audit} table records membership in each
input, retention, retained order and reasons for exclusion.
The \code{orientation} vector describes each matrix layout.
}
\seealso{\code{\link{kinship_vanraden}}, \code{\link{fit_mixfunmap}}}
\examples{
y <- cbind(A = c(1, 3), B = c(2, 4), C = c(1, 2), D = c(3, 5))
g <- cbind(C = c(0, 2), B = c(1, 0), A = c(2, 1))
rownames(g) <- c("m1", "m2")
inputs <- prepare_mixfunmap_inputs(y, g, K = kinship_vanraden(g),
                                   index = c(1, 3))
inputs$sample_ids
inputs$sample_audit
}
