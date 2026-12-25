residual_example <- function() {
  set.seed(501)
  time <- c(0, 1, 2, 4, 7, 9, 12)
  n <- 24L
  R <- .04 * exp(-.3 * abs(outer(time, time, "-")))
  y <- 2 + time / 2 + t(chol(R)) %*% matrix(rnorm(n * length(time)), ncol = n)
  K <- diag(n)
  rownames(K) <- colnames(K) <- colnames(y) <- paste0("id", seq_len(n))
  list(pheno = y, index = time, K = K, mean = mean_lop(1))
}

test_that("only the requested structures are scored on the aligned samples", {
  dat <- residual_example()
  dat$K <- dat$K[24:2, 24:2]
  models <- list("AR(1)", "IID", bad = residual_custom(
    "bad", function(par, time) -diag(length(time)), 1, 0, 10
  ))
  sel <- do.call(compare_residual_models, c(dat, list(candidates = models)))
  expect_identical(sel$table$model, c("ar1", "iid", "bad"))
  expect_equal(sel$n, 23)
  expect_equal(sel$sample_ids, colnames(dat$pheno)[-1L])
  expect_false(sel$approximate)
  expect_false(sel$table$converged[3])
  expect_match(sel$table$reason[3], "positive definite")
  expect_equal(sum(sel$table$selected), 1)
  expect_equal(sel$best_residual$name, sel$table$model[which.min(sel$table$BIC)])
  expect_output(print(sel), "Selected by BIC")
  fit <- do.call(fit_mixfunmap, c(dat, list(residual = residual_auto(models), verbose = FALSE)))
  expect_equal(fit$residual_selection$table, sel$table)
  expect_equal(fit$residual_name, sel$best_residual$name)
  expect_identical(fit$sample_ids, sel$sample_ids)
  expect_true(isTRUE(fit$usable))
})

test_that("CS and AR(1) use visit positions even on an irregular time grid", {
  x <- residual_example()
  t <- x$index
  cs <- prepare_residual(residual_cs(), t, x$pheno)
  expect_equal(residual_matrix(cs, c(log(.2), -.1)), .22 * diag(length(t)) - .02)
  ar <- prepare_residual(residual_ar1(), t, x$pheno)
  expect_equal(residual_matrix(ar, c(log(.03), -.8)),
               .03 * stats::toeplitz((-.8)^(seq_along(t) - 1L)))
  expect_equal(residual_decode(ar, c(log(.03), -.8)), c(variance = .03, rho = -.8))
  joint <- prepare_joint_residual(residual_ar1(), t, x$pheno, x$pheno, "correlated")
  par <- c(log(4), log(9), .25, atanh(-.8))
  env <- matrix(c(4, 1.5, 1.5, 9), 2)
  expect_equal(residual_matrix(joint, par),
               kronecker(env, stats::toeplitz((-.8)^(seq_along(t) - 1L))))
  expect_equal(residual_decode(joint, par), c(variance1 = 4, variance2 = 9,
                                             rho_env = .25, rho = -.8))
})

test_that("candidate validation rejects unsupported names and saved modules", {
  x <- residual_example()
  expect_error(residual_auto(), "Specify candidates")
  expect_error(residual_auto("unknown"), "Unknown residual")
  expect_error(residual_auto(c("iid", "CAR(1)")), "Unknown residual structure")
  expect_error(do.call(fit_mixfunmap, c(x, list(residual = "car1"))), "Unknown residual structure")
  old <- structure(list(kind = "car1", name = "car1"), class = "mixfunmap_residual")
  expect_error(residual_auto(old), "Unknown residual structure")
  saved <- residual_auto("iid")
  saved$candidates$car1 <- old
  expect_error(do.call(fit_mixfunmap, c(x, list(residual = saved))), "Unknown residual structure")
  expect_error(compare_residual_models_joint(x$pheno, x$pheno, x$index, K = x$K,
                                              candidates = list("ar1", old)),
               "Unknown residual structure")
  expect_error(residual_auto(c("AR1", "ar(1)")), "distinct")
  expect_error(residual_custom("x", identity, 1, 2, 3), "in bounds")
  expect_error(do.call(compare_residual_models, c(x, list(candidates = "sad1_fixed_one"))),
               "joint-model")
  expect_error(do.call(fit_mixfunmap, c(x, list(residual = "unknown"))), "Unknown residual")
})

test_that("custom and built-in kernels agree in the same working model", {
  x <- residual_example()
  custom <- residual_custom(
    "discrete", function(par, time) {
      exp(par["log_v"]) * stats::toeplitz(par["r"]^(seq_along(time) - 1L))
    }, c(log_v = log(.1), r = .5), c(log(1e-8), -.9999), c(log(100), .9999)
  )
  z <- do.call(compare_residual_models, c(x, list(candidates = list(custom, "ar1"),
                                                 criterion = "AIC")))
  expect_true(all(z$table$converged))
  expect_lt(abs(diff(z$table$AIC)), 1e-4)
  expect_true(all(z$table$tied_best))
  expect_equal(z$best_residual$name, "discrete")
  expect_equal(z$parameters$discrete[["r"]], z$parameters$ar1[["rho"]], tolerance = 1e-4)
  expect_equal(exp(z$parameters$discrete[["log_v"]]), z$parameters$ar1[["variance"]], tolerance = 1e-4)
  bad <- residual_custom("asymmetric", function(p, t) matrix(1:4, 2), 1, 0, 2)
  expect_error(do.call(compare_residual_models, c(x, list(candidates = bad))), "symmetric")
})

test_that("a joint time screen keeps the environment block, phi and P3D settings separate", {
  set.seed(5)
  n <- 40L
  tt <- 0:9
  K <- diag(n)
  dimnames(K) <- rep(list(paste0("i", seq_len(n))), 2L)
  R <- chol(.0004 * .6^abs(outer(tt, tt, "-")))
  create <- function() {
    y <- replicate(n, logistic_mu(rnorm(3, c(2, .8, 4), c(.4, .1, .7)), tt) +
                     drop(t(R) %*% rnorm(length(tt))))
    colnames(y) <- rownames(K)
    y
  }
  y1 <- create()
  y2 <- create()
  g <- matrix(sample(0:1, n * 2, replace = TRUE), 2, dimnames = list(c("m1", "m2"), rownames(K)))
  cmp <- compare_residual_models_joint(y1, y2, tt, K = K,
                                       candidates = c("ar1", "cs", "sad1_fixed_one"))
  expect_identical(cmp$table$model, c("ar1", "cs", "sad1_fixed_one"))
  expect_equal(cmp$table$df, c(10, 10, 9))
  expect_true(cmp$approximate)
  expect_equal(cmp$parameters$sad1_fixed_one[["phi"]], 1)
  expect_true(all(is.finite(cmp$table$BIC[1:2])))
  fit <- fit_mixfunmap_joint(y1, y2, tt, K = K, geno = g,
                             residual = residual_auto("ar1"), verbose = FALSE,
                             max_outer = 50L, max_reml_optim = 100L, tol_theta = .01)
  expect_true(fit$usable && fit$converged)
  expect_identical(fit$residual_name, "ar1")
  expect_lt(abs(fit$residual_parameters[["rho"]]), 1)
  scan <- scan_mixfunmap(fit, max_outer_snp = 50L, verbose = FALSE)
  expect_equal(scan$p3d_variance$resid_par, fit$resid_par)
  expect_true(all(is.finite(scan$beta[, "pval"])))
})
