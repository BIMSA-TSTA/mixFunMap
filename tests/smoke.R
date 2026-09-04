library(mixFunMap)

set.seed(11)
time <- seq(1, 6, length.out = 6)
geno <- matrix(
  c(
    0, 0, 1, 1, 0, 1, 0, 1,
    0, 1, 0, 1, 0, 1, 0, 1,
    1, 1, 0, 0, 1, 0, 1, 0
  ),
  nrow = 3,
  byrow = TRUE
)
rownames(geno) <- paste0("snp", seq_len(nrow(geno)))
sample_ids <- paste0("id", seq_len(ncol(geno)))
colnames(geno) <- sample_ids
K <- diag(ncol(geno))
dimnames(K) <- list(sample_ids, sample_ids)
theta <- c(A = 1.1, K = 0.8, T0 = 3.2)
pheno <- sapply(seq_len(ncol(geno)), function(i) {
  gompertz_mu(theta + c(0.05 * geno[1, i], 0, 0), time) +
    stats::rnorm(length(time), sd = 0.01)
})
colnames(pheno) <- sample_ids

fit <- fit_mixfunmap(
  pheno = pheno,
  index = time,
  K = K,
  mean = mean_gompertz(),
  geno = geno,
  max_outer = 2,
  max_reml_optim = 5,
  verbose = FALSE,
  damp_alpha = 0.3
)
stopifnot(isTRUE(fit$usable))

scan <- scan_mixfunmap(fit, cores = 1, max_outer_snp = 1)
stopifnot(
  inherits(scan, "mixfunmap_scan"),
  nrow(scan$beta) == nrow(geno),
  all(c("pval", "converged") %in% colnames(scan$beta))
)
