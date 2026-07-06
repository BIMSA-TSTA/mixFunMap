test_that("C++ solvers agree with the R dense solver on a small problem", {
  set.seed(101)
  time <- seq(1, 6, length.out = 6)
  geno <- matrix(c(
    0, 0, 1, 1, 0, 1, 0, 1,
    0, 1, 0, 1, 0, 1, 0, 1,
    1, 1, 0, 0, 1, 0, 1, 0
  ), nrow = 3, byrow = TRUE)
  K <- diag(ncol(geno))
  theta <- c(A = 1.1, um = 0.22, lam = 3.2)
  pheno <- sapply(seq_len(ncol(geno)), function(i) {
    gompertz_mu(theta + c(0.05 * geno[1, i], 0, 0), time) +
      stats::rnorm(length(time), sd = 0.01)
  })

  fit_r <- qkfunmap_null(
    pheno = pheno, t = time, K = K,
    max_outer = 2, max_reml_optim = 5,
    verbose = FALSE, damp_alpha = 0.3,
    solver = "R_dense"
  )
  fit_cpp <- qkfunmap_null(
    pheno = pheno, t = time, K = K,
    max_outer = 2, max_reml_optim = 5,
    verbose = FALSE, damp_alpha = 0.3,
    solver = "cpp_dense"
  )
  fit_h <- qkfunmap_null(
    pheno = pheno, t = time, K = K,
    max_outer = 2, max_reml_optim = 5,
    verbose = FALSE, damp_alpha = 0.3,
    solver = "henderson"
  )

  expect_true(fit_r$usable)
  expect_true(fit_cpp$usable)
  expect_true(fit_h$usable)
  expect_equal(fit_cpp$theta, fit_r$theta, tolerance = 1e-8)
  expect_equal(fit_h$theta, fit_r$theta, tolerance = 1e-4)
})
