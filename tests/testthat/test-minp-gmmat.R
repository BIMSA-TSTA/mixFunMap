test_that("Bonferroni minP helper handles invalid values and fixed denominator", {
  p <- rbind(
    c(0.10, 0.02, 0.40),
    c(NA, 0.50, 0.25),
    c(NA, NA, NA)
  )
  result <- mixFunMap:::adjust_minp_bonferroni(p, n_tests = 4L)
  expect_equal(result$raw, c(0.02, 0.25, NA_real_))
  expect_equal(result$adjusted, c(0.08, 1, NA_real_))
  expect_identical(result$n_tests, rep(4L, 3L))
  expect_equal(result$n_valid, c(3, 2, 0))
  expect_error(
    mixFunMap:::adjust_minp_bonferroni(p, n_tests = 2L),
    "cannot be smaller"
  )
})

test_that("GMMAT minP returns per-index audits and corrected marker tests", {
  skip_if_not_installed("GMMAT")
  set.seed(4201)
  n <- 30L
  tt <- 3L
  ids <- paste0("id", seq_len(n))
  geno <- matrix(
    stats::rbinom(5L * n, size = 2L, prob = 0.35),
    nrow = 5L,
    dimnames = list(paste0("m", 1:5), ids)
  )
  pheno <- matrix(
    stats::rnorm(tt * n), nrow = tt,
    dimnames = list(NULL, ids)
  )
  Q <- matrix(stats::rnorm(n), ncol = 1L, dimnames = list(ids, "PC1"))
  K <- diag(n)
  dimnames(K) <- list(ids, ids)
  result <- scan_minp_gmmat(
    pheno, geno, seq_len(tt), Q = Q, K = K,
    maxiter = 100L, retain_marker = "m1"
  )

  expect_identical(result$marker, rownames(geno))
  expect_equal(result$pval, pmin(1, tt * result$min_p_raw), tolerance = 1e-12)
  expect_identical(dim(attr(result, "p_by_index")), c(5L, 3L))
  expect_identical(nrow(attr(result, "index_audit")), 3L)
  expect_length(attr(result, "retained_markers")$m1, 3L)
  expect_identical(attr(result, "ncores"), 1L)

  parallel_result <- scan_minp_gmmat(
    pheno, geno, seq_len(tt), Q = Q, K = K,
    maxiter = 100L, ncores = 2L, retain_marker = "m1"
  )
  expect_equal(parallel_result$pval, result$pval, tolerance = 0)
  expect_equal(
    attr(parallel_result, "p_by_index"),
    attr(result, "p_by_index"),
    tolerance = 0
  )
  expect_identical(attr(parallel_result, "ncores"), 2L)
})
