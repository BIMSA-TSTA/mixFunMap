test_that("high-level fit-scan-effect workflow runs on a small deterministic fixture", {
  set.seed(44)
  n <- 10L
  m <- 8L
  sample_ids <- paste0("id", seq_len(n))
  time <- seq(1, 5)
  geno <- matrix(stats::rbinom(m * n, size = 1, prob = 0.35), nrow = m)
  geno[, 1:2] <- c(0, 1)
  rownames(geno) <- paste0("snp", seq_len(m))
  colnames(geno) <- sample_ids
  K <- kinship_vanraden(geno)
  dimnames(K) <- list(sample_ids, sample_ids)
  theta <- c(A = 1, K = 0.8, T0 = 3)
  pheno <- vapply(seq_len(n), function(i) {
    gompertz_mu(theta + c(A = 0.12 * geno[1, i], K = 0, T0 = 0), time) +
      stats::rnorm(length(time), sd = 0.01)
  }, numeric(length(time)))
  colnames(pheno) <- sample_ids

  fit <- fit_mixfunmap(
    pheno = pheno,
    index = time,
    Q = NULL,
    K = K,
    mean = mean_gompertz(),
    geno = geno,
    max_outer = 2,
    max_reml_optim = 5,
    verbose = FALSE,
    damp_alpha = 0.3
  )
  expect_s3_class(fit, "mixfunmap_fit")
  expect_true(isTRUE(fit$usable))
  expect_false(fit$fix_tau3)
  expect_identical(fit$sample_ids, colnames(pheno))
  expect_true(all(fit$sample_audit$retained))

  scan <- scan_mixfunmap(
    fit,
    cores = 1,
    max_outer_snp = 1
  )
  expect_s3_class(scan, "mixfunmap_scan")
  expect_equal(nrow(scan$beta), nrow(geno))

  scan_reduced <- scan_mixfunmap(
    fit,
    geno = geno[1:2, , drop = FALSE],
    test = "p3d_lrt",
    snp_effect_parameters = c("A", "K"),
    cores = 1,
    max_outer_snp = 2,
    tol_theta = 1
  )
  expect_identical(scan_reduced$test_spec$df, 2L)
  expect_identical(scan_reduced$test_spec$excluded_parameters, "T0")
  expect_equal(unname(scan_reduced$beta[, "betaT0"]), c(0, 0), tolerance = 0)
  expect_equal(scan_reduced$beta[, "pval"], scan_reduced$beta[, "lrt_pval"])

  curves <- estimate_genotype_curves(
    scan, geno = geno, snp = "top", background = "null_centered"
  )
  expect_s3_class(curves, "mixfunmap_genotype_curves")
  expect_equal(nrow(curves$curves), 2L * length(time))
  expect_equal(
    sum(curves$genotype_frequencies$n_genotype),
    n
  )
  genetic_sd <- estimate_genetic_sd(curves, method = "both")
  expect_s3_class(genetic_sd, "mixfunmap_genetic_sd")
  expect_equal(nrow(genetic_sd$curve), 2L * length(time))
  expect_true(all(genetic_sd$curve$genetic_sd >= 0))

  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_s3_class(plot_fit(fit), "ggplot")
  expect_s3_class(plot_qq(scan), "ggplot")
  expect_s3_class(plot_manhattan(scan), "ggplot")
})

test_that("all curve-parameter kinship variances are free by default", {
  expect_identical(formals(fit_mixfunmap)$fix_tau3, FALSE)
  expect_identical(formals(fit_curve_param_LMM)$fix_tau3, FALSE)
  expect_identical(formals(qkfunmap_null)$fix_tau3, FALSE)
  expect_identical(
    formals(getFromNamespace("wald_test_snp", "mixFunMap"))$fix_tau3,
    FALSE
  )
  expect_identical(formals(scan_snp_QK)$fix_tau3, FALSE)
})
