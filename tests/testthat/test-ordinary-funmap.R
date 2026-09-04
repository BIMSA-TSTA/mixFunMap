ordinary_test_data <- function() {
  set.seed(2107)
  n <- 30L
  index <- seq_len(6L)
  ids <- paste0("sample", seq_len(n))
  geno <- rbind(
    ternary = rep(0:2, each = 10L),
    binary = rep(c(0, 2), each = 15L),
    sparse = c(rep(0, 14L), rep(1, 2L), rep(2, 14L)),
    constant = rep(0, n)
  )
  colnames(geno) <- ids
  theta <- c(A = 1, K = 0.55, T0 = 3)
  pheno <- sapply(seq_len(n), function(i) {
    logistic_mu(theta + c(0.04 * geno["ternary", i], 0, 0), index) +
      stats::rnorm(length(index), sd = 0.035)
  })
  colnames(pheno) <- ids
  list(pheno = pheno, geno = geno, index = index)
}

test_that("ordinary FunMap supports binary and three-group tests", {
  x <- ordinary_test_data()
  result <- scan_ordinary_funmap(
    x$pheno, x$geno[c("ternary", "binary"), , drop = FALSE], x$index,
    retain_marker = "ternary"
  )

  expect_identical(result$df, c(6L, 3L))
  expect_identical(result$n_group_used, c(3L, 2L))
  expect_true(all(is.finite(result$lrt_pval)))
  expect_true(all(is.finite(result$wald_pval)))
  retained <- attr(result, "retained_markers")$ternary
  expect_identical(dim(retained$theta), c(3L, 3L))
  expect_setequal(retained$effect_curves$contrast, c("1-0", "2-0", "2-1"))
})

test_that("ordinary FunMap omits missing calls and sparse groups explicitly", {
  x <- ordinary_test_data()
  geno <- x$geno[c("ternary", "sparse"), , drop = FALSE]
  geno["ternary", 1L] <- NA_real_

  expect_error(
    scan_ordinary_funmap(x$pheno, geno["ternary", , drop = FALSE], x$index),
    "missing_genotype"
  )
  result <- scan_ordinary_funmap(
    x$pheno, geno, x$index,
    missing_genotype = "omit", sparse_group = "omit"
  )
  expect_identical(result$n_omitted_missing, c(1L, 0L))
  expect_identical(result$n_omitted_sparse, c(0L, 2L))
  expect_identical(result$df, c(6L, 3L))
  expect_identical(result$n_used, c(29L, 28L))
  expect_true(all(is.finite(result$pval)))
})

test_that("ordinary FunMap validates genotypic calls and supports dosage additivity", {
  x <- ordinary_test_data()
  dosage <- matrix(
    seq(0, 2, length.out = ncol(x$pheno)), nrow = 1L,
    dimnames = list("dosage", colnames(x$pheno))
  )
  expect_error(
    scan_ordinary_funmap(x$pheno, dosage, x$index),
    "genetic_model = 'additive'"
  )
  result <- scan_ordinary_funmap(
    x$pheno, dosage, x$index, genetic_model = "additive",
    retain_marker = "dosage"
  )
  expect_identical(result$df, 3L)
  expect_true(is.finite(result$pval))
  expect_true(is.finite(result$wald_pval))
  expect_identical(attr(result, "retained_markers")$dosage$groups, c(0, 2))
})

test_that("ordinary FunMap null fits can be reused and invalid markers are audited", {
  x <- ordinary_test_data()
  null_fit <- fit_ordinary_funmap(x$pheno, x$index)
  result <- scan_ordinary_funmap(
    x$pheno, x$geno[c("binary", "constant"), , drop = FALSE], x$index,
    null_fit = null_fit
  )
  expect_s3_class(null_fit, "ordinary_funmap_fit")
  expect_true(is.finite(result$pval[1L]))
  expect_true(is.na(result$pval[2L]))
  expect_false(result$converged[2L])
  expect_identical(attr(result, "ordinary_null_model"), null_fit)
})
