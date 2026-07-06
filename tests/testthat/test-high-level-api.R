test_that("high-level fit-scan-effect workflow runs on a small Gompertz simulation", {
  sim <- simulate_gompertz_qtl(
    n = 10,
    m = 8,
    time = seq(1, 5),
    qtl_effect = c(A = 0.18, um = 0, lam = 0),
    target_snr = 4,
    structure = FALSE,
    seed = 44
  )

  fit <- fit_mixfunmap(
    pheno = sim$pheno,
    index = sim$time,
    Q = sim$Q,
    K = sim$K,
    mean = mean_gompertz(),
    max_outer = 2,
    max_reml_optim = 5,
    verbose = FALSE,
    damp_alpha = 0.3
  )
  expect_s3_class(fit, "mixfunmap_fit")
  expect_true(isTRUE(fit$usable))

  scan <- scan_mixfunmap(
    fit,
    sim$geno,
    cores = 1,
    max_outer_snp = 1
  )
  expect_s3_class(scan, "mixfunmap_scan")
  expect_equal(nrow(scan$beta), nrow(sim$geno))

  eff <- estimate_effect(scan, snp = "top")
  expect_s3_class(eff, "mixfunmap_effect")
  expect_equal(nrow(eff$effect_curve), length(sim$time))
  expect_true(is.finite(eff$abs_auc))

  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_s3_class(plot_fit(fit), "ggplot")
  expect_s3_class(plot_qq(scan), "ggplot")
  expect_s3_class(plot_manhattan(scan), "ggplot")
  expect_s3_class(plot_effect(eff), "ggplot")
  expect_s3_class(plot_effect_heatmap(list(eff)), "ggplot")
})
