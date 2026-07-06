library(mixFunMap)

raw_direct <- data.frame(
  s1 = c(0, 1),
  s2 = c(1, 0),
  s3 = c(1, 1),
  check.names = FALSE
)
out_direct <- snp_process(raw_direct, mode = "direct", maf_threshold = NULL)
stopifnot(identical(dim(out_direct), c(2L, 3L)))

raw_012 <- data.frame(
  id = c("m1", "m2"),
  s1 = c(0, 2),
  s2 = c(1, 2),
  s3 = c(2, 0),
  check.names = FALSE
)
out_012 <- snp_process(raw_012, mode = "012", marker_col = "id", maf_threshold = NULL)
stopifnot(identical(rownames(out_012), c("m1", "m2")))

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
K <- diag(ncol(geno))
theta <- c(A = 1.1, um = 0.22, lam = 3.2)
pheno <- sapply(seq_len(ncol(geno)), function(i) {
  gompertz_mu(theta + c(0.05 * geno[1, i], 0, 0), time) +
    stats::rnorm(length(time), sd = 0.01)
})

fit0 <- qkfunmap_null(
  pheno = pheno,
  t = time,
  K = K,
  max_outer = 2,
  max_reml_optim = 5,
  verbose = FALSE,
  damp_alpha = 0.3
)
stopifnot(isTRUE(fit0$usable))

scan <- qkfunmap_scan(
  fit_null = fit0,
  geno = geno,
  cores = 1,
  max_outer_snp = 1
)
stopifnot(inherits(scan, "mixfunmap_scan"))
stopifnot(identical(dim(scan$beta), c(nrow(geno), 6L)))
p <- extract_scan_pvals(scan)
stopifnot(all(p > 0 & p <= 1))

sim <- simulate_gompertz_qtl(
  n = 10,
  m = 8,
  time = seq(1, 5),
  structure = FALSE,
  qtl_effect = c(A = 0.18, um = 0, lam = 0),
  target_snr = 4,
  seed = 101
)
run <- run_simulation_once(
  sim,
  model = "QK",
  max_outer_null = 2,
  max_outer_snp = 1,
  verbose = FALSE
)
ev <- evaluate_scan_once(run$scan, qtl = sim$qtl, effect = sim$effect)
stopifnot(is.data.frame(ev), is.finite(ev$qtl_pvalue))
