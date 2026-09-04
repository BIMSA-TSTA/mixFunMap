test_that("gompertz_jac agrees with finite differences", {
  theta <- c(A = 1.2, K = 0.8, T0 = 3.5)
  time <- seq(1, 6, length.out = 6)
  eps <- 1e-6

  J <- gompertz_jac(theta, time)
  J_num <- sapply(seq_along(theta), function(j) {
    up <- theta
    dn <- theta
    up[j] <- up[j] + eps
    dn[j] <- dn[j] - eps
    (gompertz_mu(up, time) - gompertz_mu(dn, time)) / (2 * eps)
  })

  expect_equal(unname(J), unname(J_num), tolerance = 1e-4)
})

test_that("standard Gompertz invariants and C++ predictions agree", {
  theta <- c(A = 2.4, K = 0.7, T0 = 3.5)
  time <- c(-50, theta[["T0"]], seq(1, 7, length.out = 9), 50)
  mu <- gompertz_mu(theta, time)

  expect_equal(unname(gompertz_mu(theta, theta[["T0"]])), theta[["A"]] / exp(1),
               tolerance = 1e-12)
  expect_equal(gompertz_jac(theta, theta[["T0"]])[1, "K"], 0,
               tolerance = 1e-12)
  expect_equal(-gompertz_jac(theta, theta[["T0"]])[1, "T0"],
               theta[["A"]] * theta[["K"]] / exp(1), tolerance = 1e-12)
  expect_lt(mu[1], 1e-12)
  expect_equal(mu[length(mu)], theta[["A"]], tolerance = 1e-12)

  theta_mat <- rbind(theta, theta * c(1.1, 0.9, 1))
  cpp <- mixFunMap:::gompertz_mu_matrix_cpp(theta_mat, time)
  expected <- vapply(seq_len(nrow(theta_mat)), function(i) {
    gompertz_mu(theta_mat[i, ], time)
  }, numeric(length(time)))
  expect_equal(cpp, expected, tolerance = 1e-12)
})

test_that("Gompertz Q+K null fit and SNP scan return reproducible structure", {
  set.seed(11)
  time <- seq(1, 6, length.out = 6)
  geno <- matrix(c(
    0, 0, 1, 1, 0, 1, 0, 1,
    0, 1, 0, 1, 0, 1, 0, 1,
    1, 1, 0, 0, 1, 0, 1, 0
  ), nrow = 3, byrow = TRUE)
  rownames(geno) <- paste0("snp", seq_len(nrow(geno)))
  K <- diag(ncol(geno))

  theta <- c(A = 1.1, K = 0.8, T0 = 3.2)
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
    damp_alpha = 0.3,
    mean = mean_gompertz()
  )

  expect_true(isTRUE(fit0$usable))
  expect_equal(dim(fit0$theta), c(ncol(geno), 3L))

  scan <- qkfunmap_scan(
    fit_null = fit0,
    geno = geno,
    cores = 1,
    max_outer_snp = 1
  )

  expect_s3_class(scan, "mixfunmap_scan")
  expect_equal(dim(scan$beta), c(nrow(geno), 10L))
  expect_true(all(c(
    "betaA", "betaK", "betaT0", "wald3df", "lrt3df",
    "wald_pval", "lrt_pval", "pval", "converged", "outer_converged"
  ) %in% colnames(scan$beta)))
  p <- extract_scan_pvals(scan)
  expect_true(all(p > 0 & p <= 1))

  scan_lrt <- qkfunmap_scan(
    fit_null = fit0,
    geno = geno,
    cores = 1,
    max_outer_snp = 2,
    tol_theta = 1,
    test = "p3d_lrt"
  )
  expect_equal(scan_lrt$beta[, "pval"], scan_lrt$beta[, "lrt_pval"])
  expect_true(all(is.finite(scan_lrt$beta[, "lrt3df"])))
})
