test_that("custom mean works through fitting, scanning, and PSOCK", {
  set.seed(20260904)
  n <- 12L
  index <- 0:4
  ids <- paste0("id", seq_len(n))
  genotype <- rep(0:1, each = n / 2)
  geno <- rbind(marker1 = genotype, marker2 = rev(genotype))
  colnames(geno) <- ids
  pheno <- vapply(seq_len(n), function(i) {
    1 + 0.18 * genotype[i] + 0.45 * index +
      stats::rnorm(length(index), sd = 0.015)
  }, numeric(length(index)))
  colnames(pheno) <- ids
  K <- diag(n)
  dimnames(K) <- list(ids, ids)

  linear_mean <- mean_custom(
    mu = function(theta, index) theta[1] + theta[2] * index,
    jac = function(theta, index) cbind(B0 = 1, B1 = index),
    init = function(pheno, index) {
      y <- rowMeans(pheno, na.rm = TRUE)
      coef <- stats::lm.fit(cbind(1, index), y)$coefficients
      stats::setNames(as.numeric(coef), c("B0", "B1"))
    },
    par_names = c("B0", "B1"),
    name = "linear"
  )
  fit <- fit_mixfunmap(
    pheno, index, K = K, geno = geno, mean = linear_mean,
    max_outer = 3, max_reml_optim = 8, verbose = FALSE,
    damp_alpha = 0.5
  )
  expect_true(fit$usable)
  expect_identical(fit$mean$par_names, c("B0", "B1"))
  expect_equal(dim(fit$theta), c(n, 2L))

  serial <- scan_mixfunmap(
    fit, geno = geno, cores = 1, max_outer_snp = 2,
    snp_effect_parameters = "B0"
  )
  parallel <- scan_mixfunmap(
    fit, geno = geno, cores = 2, max_outer_snp = 2,
    snp_effect_parameters = "B0"
  )
  expect_s3_class(serial, "mixfunmap_scan")
  expect_identical(serial$test_spec$df, 1L)
  expect_equal(serial$beta, parallel$beta, tolerance = 1e-10)
  expect_s3_class(plot_fit(fit), "ggplot")
})
