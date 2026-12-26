\name{kinship_vanraden}
\alias{kinship_vanraden}
\title{Compute a genomic kinship matrix from marker dosages}
\usage{
kinship_vanraden(geno)
}
\arguments{
  \item{geno}{Numeric marker-by-sample matrix of allele dosages. Use column
  names to identify samples. Missing dosages are allowed.}
}
\description{
Computes a VanRaden kinship matrix from centered marker dosages, then
stabilizes it and scales the mean diagonal to one.
}
\details{
Each missing dosage is replaced by the observed mean for its marker.
A row with no observed values is filled with zeros. The divisor for dosage
scaling is two if any dosage exceeds one and one otherwise.

Let \eqn{p_j} denote the mean scaled dosage at marker \eqn{j}. After
subtracting these row means from the scaled dosages to form \eqn{W}, the
function passes the following matrix to \code{\link{stabilize_kinship}}.
\deqn{K = W^{\mathsf{T}} W / \sum_j p_j(1-p_j)}
The denominator must be finite and positive.
}
\value{
A symmetric numeric matrix with one row and column per sample in the
column order of \code{geno}.
}
\seealso{\code{\link{prepare_mixfunmap_inputs}}, \code{\link{fit_mixfunmap}}}
\examples{
geno <- rbind(m1 = c(0, 1, 2), m2 = c(2, NA, 0), m3 = c(1, 2, 0))
colnames(geno) <- c("A", "B", "C")
K <- kinship_vanraden(geno)
mean(diag(K))
}
