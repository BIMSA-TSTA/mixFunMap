test_that("mean_sigmoid_diff resolves only matched sigmoid families", {
  time <- seq(1, 6, length.out = 6)
  theta1 <- c(A = 1.0, um = 0.20, lam = 3.0)
  theta2 <- c(A = 1.2, um = 0.25, lam = 3.2)
  y1 <- sapply(seq_len(5), function(i) gompertz_mu(theta1, time))
  y2 <- sapply(seq_len(5), function(i) gompertz_mu(theta2, time))

  mf <- resolve_diff_mean_fun(
    mean_sigmoid_diff(family = "auto"),
    pheno_env1 = y1,
    pheno_env2 = y2,
    index = time
  )
  expect_s3_class(mf, "mixfunmap_mean")
  expect_equal(mf$family, "sigmoid_diff")
  expect_true(mf$base_family %in% c("gompertz", "logistic"))
  expect_equal(mf$npar, 6L)
  expect_true(all(grepl("^E[12]_", mf$par_names)))
})

test_that("fit_mixfunmap_diff returns a difference fit object", {
  set.seed(10)
  time <- seq(1, 5)
  geno <- matrix(c(
    0, 1, 0, 1, 0, 1,
    1, 0, 1, 0, 1, 0
  ), nrow = 2, byrow = TRUE)
  rownames(geno) <- paste0("snp", seq_len(nrow(geno)))
  K <- diag(ncol(geno))
  theta1 <- c(A = 1.0, um = 0.20, lam = 3.0)
  theta2 <- c(A = 1.2, um = 0.25, lam = 3.1)
  y1 <- sapply(seq_len(ncol(geno)), function(i) gompertz_mu(theta1, time) + stats::rnorm(length(time), sd = 0.01))
  y2 <- sapply(seq_len(ncol(geno)), function(i) gompertz_mu(theta2 + c(0.05 * geno[1, i], 0, 0), time) + stats::rnorm(length(time), sd = 0.01))

  fit <- fit_mixfunmap_diff(
    y1,
    y2,
    index = time,
    K = K,
    mean = mean_sigmoid_diff(family = "gompertz"),
    cov_model = "sad1_shared_sum",
    max_outer = 1,
    max_reml_optim = 2,
    verbose = FALSE
  )
  expect_s3_class(fit, "mixfunmap_diff_fit")
  expect_equal(fit$cov_model, "sad1_shared_sum")
  expect_equal(ncol(fit$theta), 6L)

  scan <- scan_mixfunmap(fit, geno, cores = 1, max_outer_snp = 1)
  eff <- estimate_effect(scan, snp = "top")
  expect_s3_class(eff, "mixfunmap_effect")
  expect_true(all(c("env1", "env2", "diff") %in% eff$effect_curve$component))
  expect_s3_class(plot_diff_fit(fit), "ggplot")
})
