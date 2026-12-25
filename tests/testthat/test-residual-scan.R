residual_scan_data <- function() {
  set.seed(314)
  n <- 16L
  tt <- c(0, 1, 3, 4, 7, 9, 12)
  K <- crossprod(matrix(rnorm(n * n), n, n)) / n + diag(n)
  Q <- matrix(scale(rnorm(n)), n, 1)
  y <- replicate(n, plogis((tt - 5) / 2) * rnorm(1, 1, .2) + rnorm(length(tt), sd = .1))
  g <- matrix(sample(0:2, n * 4, replace = TRUE), 4, n)
  colnames(K) <- rownames(K) <- colnames(y) <- rownames(Q) <- colnames(g) <- paste0("i", seq_len(n))
  rownames(g) <- paste0("m", 1:4)
  list(pheno = y, index = tt, Q = Q, K = K, geno = g, verbose = FALSE)
}

test_that("the default remains SAD(1) and fitted alternatives reach REML convergence", {
  dat <- residual_scan_data()
  old <- do.call(fit_mixfunmap, dat)
  explicit <- do.call(fit_mixfunmap, c(dat, list(residual = residual_sad1())))
  expect_identical(old$theta, explicit$theta)
  expect_identical(old$ml_nll, explicit$ml_nll)
  custom <- residual_custom(
    "exponential", function(par, time) par["s2"] * exp(-par["alpha"] * abs(outer(time, time, "-"))),
    c(s2 = .1, alpha = .3), c(.0001, .001), c(10, 3)
  )
  for (spec in list(residual_iid(), residual_cs(), residual_ar1(), custom)) {
    fit <- do.call(fit_mixfunmap, c(dat, list(residual = spec)))
    expect_true(fit$usable && fit$converged)
    expect_equal(fit$reml_convergence, 0)
    expect_identical(fit$residual_name, spec$name)
    expect_true(all(is.finite(fit$residual_parameters)))
  }
})

test_that("batch and ordinary P3D scans retain the chosen covariance", {
  dat <- residual_scan_data()
  dat$var_method <- "fixed"
  dat$max_outer <- 2L
  for (mean in list(mean_logistic(), mean_gompertz(), mean_lop(3L))) {
    for (spec in c("iid", "cs", "ar1", "sad1")) {
      fit <- do.call(fit_mixfunmap, c(dat, list(mean = mean, residual = spec)))
      auto <- scan_mixfunmap(fit, max_outer_snp = 2L)
      legacy <- scan_mixfunmap(fit, optimization = "legacy", max_outer_snp = 2L)
      expect_true(all(is.finite(auto$beta)))
      expect_equal(auto$beta, legacy$beta, tolerance = 1e-7)
    }
  }
})

test_that("custom P3D scans and refits use the fitted parameters after serialization", {
  dat <- residual_scan_data()
  dat$var_method <- "fixed"
  dat$mean <- mean_lop(2L)
  dat$max_outer <- 2L
  dat$var_init <- list(tau2 = rep(.1, 3), resid_par = c(log(.03), -.4))
  ar <- do.call(fit_mixfunmap, c(dat, list(residual = "ar1")))
  custom <- residual_custom(
    "discrete", function(par, time) {
      i <- seq_along(time)
      par["v"] * par["r"]^abs(outer(i, i, "-"))
    },
    c(v = .1, r = .5), c(.001, -.95), c(1, .95)
  )
  dat$var_init$resid_par <- c(.03, -.4)
  fit <- do.call(fit_mixfunmap, c(dat, list(residual = custom, engine = "R_dense")))
  expect_equal(fit$ml_nll, ar$ml_nll, tolerance = 1e-7)
  expect_equal(fit$residual_parameters, c(v = .03, r = -.4))
  fit <- unserialize(serialize(fit, NULL))
  fit$resid_cov$fun <- function(...) stop("The callback is unavailable on this worker")
  for (test in c("wald", "p3d_lrt")) {
    scan <- scan_mixfunmap(fit, test = test)
    ref <- scan_mixfunmap(ar, test = test)
    expect_true(all(is.finite(scan$beta)))
    expect_equal(scan$beta, ref$beta, tolerance = 1e-6)
  }
  curves <- estimate_genotype_curves(scan, snp = "m1")
  expect_true(curves$diagnostics$refit_converged)
  expect_lt(curves$diagnostics$max_abs_beta_difference, 1e-5)
})
