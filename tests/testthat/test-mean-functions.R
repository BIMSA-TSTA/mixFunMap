test_that("logistic_jac agrees with finite differences", {
  theta <- c(A = 1.4, K = 0.7, T0 = 3.2)
  time <- seq(1, 6, length.out = 7)
  eps <- 1e-6

  mu <- logistic_mu(theta, time)
  expect_length(mu, length(time))
  expect_true(all(is.finite(mu)))

  J <- logistic_jac(theta, time)
  J_num <- sapply(seq_along(theta), function(j) {
    up <- theta
    dn <- theta
    up[j] <- up[j] + eps
    dn[j] <- dn[j] - eps
    (logistic_mu(up, time) - logistic_mu(dn, time)) / (2 * eps)
  })

  expect_equal(unname(J), unname(J_num), tolerance = 1e-4)
})

test_that("mean-function constructors expose the common interface", {
  g <- mean_gompertz()
  l <- mean_logistic()

  for (mf in list(g, l)) {
    expect_s3_class(mf, "mixfunmap_mean")
    expect_true(all(c("name", "npar", "par_names", "mu", "jac", "init", "clip") %in% names(mf)))
    expect_equal(length(mf$par_names), mf$npar)
    expect_true(is.function(mf$mu))
    expect_true(is.function(mf$jac))
    expect_true(is.function(mf$init))
  }
})

test_that("automatic sigmoid selection records a selected family", {
  set.seed(1)
  time <- seq(1, 6, length.out = 8)
  theta <- c(A = 1.2, um = 0.25, lam = 3.4)
  pheno <- sapply(seq_len(8), function(i) {
    gompertz_mu(theta, time) + stats::rnorm(length(time), sd = 0.01)
  })

  mf <- resolve_mean_fun(mean_sigmoid(family = "auto"), pheno = pheno, index = time)
  expect_s3_class(mf, "mixfunmap_mean")
  expect_true(mf$name %in% c("gompertz", "logistic"))
  expect_true(is.data.frame(mf$model_selection))
  expect_true(any(mf$model_selection$selected))
})
